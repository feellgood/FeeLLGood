#!/usr/bin/env python3
# Néel skyrmion in a thin disk with interfacial Dzyaloshinskii-Moriya interaction.
#
# The sample is a disk 80 nm in diameter and 2 nm thick, with a perpendicular uniaxial anisotropy
# and an interfacial DMI (key DMI_interfacial: constant D in J/m, thickness of the magnetic layer
# in m and interface normal, oriented from the ferromagnet towards the heavy metal: here
# [0, 0, 1], the heavy metal is on top of the disk; the effective constant is
# D/thickness = 3 mJ/m^2). It is meshed in
# nb_layers structured layers through the thickness: with the default 2 layers, the
# demagnetizing energy of the initial state is within 0.03% of its converged value (0.1% with a
# single layer, error divided by 4 each time the number of layers is doubled). The initial
# magnetization is a Néel skyrmion of radius 10 nm: down in the center, up at the edge, with the
# in-plane component pointing towards the center, which is the chirality favored by a positive
# D. The skyrmion relaxes to its equilibrium radius; the DMI energy is saved in the
# evolution file (column E_DMI_interfacial).
#
# The initial magnetization is a JavaScript function of the position (x, y, z), in metres; it
# returns [mx, my, mz]. Requires the gmsh python module (pip install gmsh).

import json
import gmsh

# Names of generated files.
file_basename = "skyrmion"
mesh_filename = file_basename + ".msh"
json_filename = file_basename + ".json"

# Dimensions in nm, and number of layers of elements through the thickness.
radius = 40
thickness = 2
mesh_size = 2
nb_layers = 2

# Mesh: the bottom face of the disk, centered on the origin, is extruded along z in nb_layers
# layers of equal thickness, so that the nodes lie on nb_layers + 1 planes.
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
gmsh.model.add(file_basename)
bottom = gmsh.model.occ.addDisk(0, 0, -thickness / 2, radius, radius)
extruded = gmsh.model.occ.extrude([(2, bottom)], 0, 0, thickness, numElements=[nb_layers])
gmsh.model.occ.synchronize()
disk = [tag for dim, tag in extruded if dim == 3]
gmsh.model.addPhysicalGroup(3, disk, 300)
gmsh.model.setPhysicalName(3, 300, "disk")
gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
gmsh.model.mesh.generate(3)
gmsh.write(mesh_filename)
gmsh.finalize()

# Initial magnetization: polar angle theta(r) = 2 atan(exp((R - r)/w)), R = 10 nm, w = 3 nm,
# in-plane component along -r.
initial_magnetization = """function(x, y, z) {
    var r = sqrt(x*x + y*y);
    if (r < 1e-12) return [0, 0, -1];
    var theta = 2*atan(exp((10e-9 - r)/3e-9));
    return [-sin(theta)*x/r, -sin(theta)*y/r, cos(theta)];
}"""

# Simulation settings.
settings = {
    "outputs": {
        "file_basename": file_basename,
        "evol_time_step": 1e-12,
        "final_time": 1e-10,
        "evol_columns": [
            "t", "<Mx>", "<My>", "<Mz>",
            "E_ex", "E_aniso", "E_demag", "E_DMI_interfacial", "E_tot"
        ],
        "mag_config_every": 20
    },
    "mesh": {
        "filename": mesh_filename,
        "length_unit": 1e-9,
        "volume_regions": {
            "disk": {
                "Ms": 5.8e5,
                "Ae": 1.5e-11,
                "K": 8e5,
                "uk": [0, 0, 1],
                "DMI_interfacial": {
                    "D": 3e-3 * thickness * 1e-9,
                    "thickness": thickness * 1e-9,
                    "normal": [0, 0, 1]
                },
                "alpha_LLG": 0.3
            }
        }
    },
    "initial_magnetization": initial_magnetization,
    "time_integration": {
        "min(dt)": 1e-18,
        "max(dt)": 1e-13
    }
}
with open(json_filename, "w") as outfile:
    json.dump(settings, outfile, indent=4)
    outfile.write("\n")

print(f"Prepared simulation of a skyrmion: {mesh_filename} and {json_filename}")
print(f"Simulate with: feellgood {json_filename}")
