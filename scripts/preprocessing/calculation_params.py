#Made by Madalyn Oliver

#This script calculates the face length and outward normal vector components for all cell faces, as well as cell area
   #^Face lengths are scaled to down to centimeters by treating every 100,000 m as 1 cm
#It then records which cells own a face, allowing us to know each cell's neighboring cells
#If a cell does not have 4 neighbors, "-1" will appear as a neighbor, allowing us to identify it as a boundary cell
#Assigns the boundary conditions for all of the boundary faces, 0 for vacuum, 1 for incoming current (panhandle top), default -1 if its an interior face
#All relevant parameters are then returned in a .npz file


import numpy as np
import argparse
from pathlib import Path
from collections import defaultdict #this speeds up my dictionary creation for identifying boundary cells


#directories
PROJECT_ROOT = Path(__file__).resolve().parents[2]
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"

parser = argparse.ArgumentParser(description="Export face geometry for the Texas quad sweep.")
parser.add_argument("--level", type=int, choices=range(3), default=0)
parser.add_argument("--geometry-only", action="store_true",
                    help="Export directly from the Gmsh mesh for homogeneous verification.")
args = parser.parse_args()
level = args.level
MESH_PARAMS_FILE = PROCESSED_DIR / f"mesh_params_ref{level}.npz"

if args.geometry_only:
    # The homogeneous test supplies its own materials, source, and inflow.
    import meshio

    mesh_file = PROJECT_ROOT / "meshes" / "generated" / f"tx_mesh_ref{level}.msh"
    if not mesh_file.is_file():
        raise SystemExit(f"Missing {mesh_file}. Run Quads_Meshing.py first.")
    mesh = meshio.read(mesh_file)
    nodes = mesh.points[:, :2]
    quads = mesh.get_cells_type("quad")
    if not len(quads) or len(mesh.get_cells_type("triangle")):
        raise ValueError("The verification mesh must contain quadrilaterals and no triangles.")
else:
    # For a production case, keep the region assignments and boundary tags.
    with np.load(MESH_PARAMS_FILE, allow_pickle=False) as dat:
        nodes = dat['nodes']
        quads = dat['quads']
        cell_mat = dat['cell_mat']
        cell_source = dat['cell_source']
        panhandle_edges = dat['panhandle_edges']

#Defining variables, arrays, and lists
m_to_cm_scaler = 100000. #every 100,000 meters will become 1 cm
n_cells = len(quads)
normals = np.zeros((n_cells, 4, 2)) #one row per cell, 4 faces, 2 coordinates, 0=x, 1=y
face_lengths = np.zeros((n_cells, 4)) #one row per cell, 4 faces
face_owners = defaultdict(list) #my auto dictionary, default value is an empty list
#^this basically makes it so i don't need to create a key every time, i can just declare a key
  # and it automatically creates it
cell_neighbors = np.full((n_cells, 4), -1, dtype=int)
 # ^ recording each cell's 4 neighbors, if -1 is leftover after iteration then it is a boundary cell
boundary_cells = [] #recording boundary cells as well in case it is needed
transport_nodes = nodes/m_to_cm_scaler #applying the scale to the node coordinates
#using these scaled nodes gives face lengths in model cm and cell areas in model cm^2
cell_areas = np.zeros(n_cells) #getting area for each cell


#face length, normal vector, and cell area calculations + assigning cell face ownerships

#in this I use both the nodes and quads parameters. 
    # the first quad index is the cell number, the second index is the face number
    # ^ together, they hold a node label which is a single integer
    # we use this to find our node, which holds the x and y coordinates of the node
    # we do this for the next cell on the node by adding 1 on the quad face number index
    # ^ now that we have two adjacent node coordinates, we can calculate the face length
    # The left-hand normal points outward for clockwise cells. The signed
    # area below tells us when to flip all four normals.

for i in range(n_cells): #iterating over each cell

    area_dblsum = 0. #area summation for each cell, it is double because we are doing the centroid cross product

    for f in range(4): #iterating over each face

        #grabbing current face node labels
        node_a = quads[i,f]
        node_b = quads[i, (f+1)%4] #using the remainder to loop back to node 0

        #getting node coordinates
        start = transport_nodes[node_a]
        stop = transport_nodes[node_b]

        cross = (start[0]*stop[1]) - (stop[0]*start[1]) #cross product which gives double area (centroid area calculation)
        area_dblsum += cross

        delta_coords = stop-start #calculates [delta_x, delta_y]

        face_length = np.sqrt((delta_coords[0]**2)+(delta_coords[1]**2)) #face length calculation
        if not np.isfinite(face_length) or face_length <= 0:
            raise ValueError(f"Invalid length at cell {i}, face {f}")

        n_x = -delta_coords[1]/face_length #outward normal x-component calculation
        n_y = delta_coords[0]/face_length #outward normal y-component calculation

        face_lengths[i, f] = face_length #recording current face length for current cell in the iteration
        normals[i, f] = [n_x, n_y] #recording outward normal vector components for the current face

        face_key = tuple(sorted((node_a, node_b))) #sorted tuple containing a face's node labels
        #^need this to be sorted because a face may have a node pair (22, 47) and another could have (47, 22)
         # ^without the sorting, these same node pairs will register as different faces & not count as neighbors

        face_owners[face_key].append((i, f)) #now it is recorded that cell i, face f owns node pair (a, b)

    #Finally, recording area of the cell, dividing by 2 because it is double area
    if not np.isfinite(area_dblsum) or area_dblsum == 0:
        raise ValueError(f"Invalid area at cell {i}")
    if area_dblsum > 0:
        normals[i] *= -1
    cell_areas[i] = 0.5 * np.abs(area_dblsum)


# Neighbor assignment

for face_key, owners in face_owners.items():

    #If a face is interior it will have two owners, I record the ownership
     #If a face is on the boundary it has 1 owner, leaving it as -1 indicates this face is on the boundary
    if len(owners) == 2:
        cell_a, face_a = owners[0]
        cell_b, face_b = owners[1]

        cell_neighbors[cell_a, face_a] = cell_b
        cell_neighbors[cell_b, face_b] = cell_a
    elif len(owners) > 2:
        raise ValueError(f"Edge {face_key} has more than two neighboring cells")

if args.geometry_only:
    # Keep this separate from the export with production material assignments.
    output = PROCESSED_DIR / f"calculation_geometry_ref{level}.npz"
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(output, cell_areas=cell_areas, face_lengths=face_lengths,
             normals=normals, cell_neighbors=cell_neighbors)
    print(f"Saved geometry for {n_cells:,} cells to {output}")
    raise SystemExit(0)

#Recording boundary cell IDs
for i, cell in enumerate(cell_neighbors):
    #if -1 is a cell neighbor, we know it is a boundary cell
    if -1 in cell:
        boundary_cells.append(i)

boundary_cells = np.asarray(boundary_cells, dtype=int)

#getting the boundary conditions for all cells, 0 = vacuum, 1 = incoming current (panhandle top), -1 = interior face, no BC
face_bc = np.full((n_cells, 4), -1, dtype=int)

#default all boundary faces as the vacuum BC ID, 0. remember all -1 entries in cell neighbors indicate a boundary face
#this tells you both the boundary condition and which faces are on the boundary
face_bc[cell_neighbors==-1]=0


#going through the panhandle edges and finding the face keys in face owners which match up
for edge in panhandle_edges:
    face_key = tuple(sorted(edge)) #same process as earlier, face keys hold the node label pairs, now we are finding them for the panhandle edges
    owners = face_owners.get(face_key, ())
    if len(owners) != 1:
        raise ValueError(f"Tagged panhandle edge {face_key} must belong to one boundary cell.")
    cell_ID, face_ID = owners[0]
    face_bc[cell_ID, face_ID] = 1 #rewrite it as the incoming current BC


#Saving a .npz file with all the parameters necessary for calculations
np.savez(PROCESSED_DIR / f"calculation_params_ref{level}.npz", cell_mat=cell_mat, cell_source=cell_source,
         quads=quads, normals=normals, face_lengths=face_lengths, cell_neighbors=cell_neighbors,
         boundary_cells=boundary_cells, cell_areas=cell_areas, face_bc=face_bc)


