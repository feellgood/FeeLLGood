#!/usr/bin/env python3
"""
Interfacial DMI with an arbitrary interface normal: invariance of a skyrmion relaxation under a
rotation applied together to the sample, the magnetization, the anisotropy axis and the normal.

Sample: the Néel skyrmion of examples/example9.py. Disk 80 nm in diameter and 2 nm thick (2
structured layers, mesh size 2 nm), Ms = 5.8e5 A/m, A = 1.5e-11 J/m, K = 8e5 J/m^3 along the
normal, DMI_interfacial D = 6e-12 J/m, thickness = 2 nm (D/thickness = 3 mJ/m^2), alpha = 0.3.
Initial state: Néel skyrmion of radius 10 nm, core along -n, in-plane magnetization towards the
center (chirality favored by D > 0). Relaxation during 100 ps.

Two runs:
  - "reference": disk axis and normal along z;
  - "rotated":   mesh nodes p -> R p, initial magnetization m(p) -> R m(R^T p), uk = R e_z and
                 normal = 2.5 R e_z (not unit: the settings reader must normalize it), with R the
                 rotation of ANGLE rad about AXIS. The normal is then oblique, about
                 (0.395, -0.071, 0.916).

The nodes keep their numbering in the rotated mesh, so the magnetizations are compared node by
node. The script checks:
  - the initial states: |m_rot - R m| below the printing precision of the .sol files (this also
    checks the node numbering and the rotated initial function);
  - every energy term of the evolution files (E_ex, E_aniso, E_demag, E_DMI_interfacial, E_tot)
    at every saved time, relative difference below TOL_E;
  - the final magnetization: max over the nodes of |m_rot - R m| below TOL_M;
  - the final skyrmion, each run in its own disk frame (axis = normal): radius where m.n = 0 (from
    the profile of m.n averaged in 1 nm rings), m.n at the core, mean radial and azimuthal
    components m_r and m_phi in the wall (|m.n| < 0.5). The radii must agree within TOL_R, the
    other quantities within TOL_W, and the wall must be a Néel wall pointing towards the center
    (m_r < -0.9) in both runs.

The demagnetizing field is not exactly invariant under a rotation of the mesh (relative difference
about 1e-5 on E_demag from the first step): it sets the size of the differences. An error in the
interfacial DMI (sign, missing or wrong component, normal not normalized) gives differences of
order 1 on m_r, on the radius or on E_DMI_interfacial.

Usage: dmi_rotation.py [path to feellgood], from any directory, with a python that has the gmsh
module. Each run takes about 3 min on 8 cores. Exit status 0 if all the checks pass.
"""

import json
import os
import subprocess
import sys

import gmsh
import numpy as np

AXIS, ANGLE = [1, 2, 3], 0.7         # rotation of the second run
NORMAL_SCALE = 2.5                   # the normal of the rotated run is given with this norm

TOL_INIT = 1e-7                      # initial states, printing precision of the .sol files
TOL_E = 5e-4                         # relative difference on every energy term
TOL_M = 2e-3                         # max over the nodes of |m_rot - R m|
TOL_R = 0.05e-9                      # skyrmion radius (m)
TOL_W = 1e-3                         # core m.n, wall m_r and m_phi

RADIUS, THICKNESS = 40e-9, 2e-9      # disk (m)
MESH_SIZE, NB_LAYERS = 2e-9, 2
R0, WALL = 10e-9, 3e-9               # initial skyrmion radius and wall width (m)
D_INTERF = 3e-3 * THICKNESS          # J/m
ENERGIES = ["E_ex", "E_aniso", "E_demag", "E_DMI_interfacial", "E_tot"]


def rotation(axis, angle):
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def build_meshes(R):
    """reference mesh of the disk (nm), and the same mesh with the nodes rotated by R"""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("disk")
    r, t = RADIUS * 1e9, THICKNESS * 1e9
    bottom = gmsh.model.occ.addDisk(0, 0, -t / 2, r, r)
    extruded = gmsh.model.occ.extrude([(2, bottom)], 0, 0, t, numElements=[NB_LAYERS])
    gmsh.model.occ.synchronize()
    disk = [tag for dim, tag in extruded if dim == 3]
    gmsh.model.addPhysicalGroup(3, disk, 300)
    gmsh.model.setPhysicalName(3, 300, "disk")
    gmsh.option.setNumber("Mesh.MeshSizeMax", MESH_SIZE * 1e9)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.model.mesh.generate(3)
    gmsh.write("reference.msh")
    tags, coords, _ = gmsh.model.mesh.getNodes()
    coords = np.asarray(coords).reshape(-1, 3)
    for tag, p in zip(tags, coords):
        gmsh.model.mesh.setNode(int(tag), list(R @ p), [])
    gmsh.write("rotated.msh")
    gmsh.finalize()
    return coords[np.argsort(tags)] * 1e-9  # positions of the reference nodes, by tag (m)


def initial_function(R):
    """JavaScript function of the rotated position: R m(R^T p), m the skyrmion of example9"""
    r = lambda i, j: repr(float(R[i, j]))
    rows = ", ".join(" + ".join(f"{r(i, j)}*m[{j}]" for j in range(3)) for i in range(3))
    return ("function(X, Y, Z) {\n"
            f"  var x = {r(0, 0)}*X + {r(1, 0)}*Y + {r(2, 0)}*Z;\n"
            f"  var y = {r(0, 1)}*X + {r(1, 1)}*Y + {r(2, 1)}*Z;\n"
            "  var r = sqrt(x*x + y*y); var m;\n"
            "  if (r < 1e-12) m = [0, 0, -1]; else {\n"
            f"    var theta = 2*atan(exp(({R0!r} - r)/{WALL!r}));\n"
            "    m = [-sin(theta)*x/r, -sin(theta)*y/r, cos(theta)]; }\n"
            f"  return [{rows}];\n}}")


def settings(name, R, normal_scale):
    n = R @ np.array([0.0, 0.0, 1.0])
    return {
        "outputs": {"file_basename": name, "evol_time_step": 1e-12, "final_time": 1e-10,
                    "evol_columns": ["t", "<Mx>", "<My>", "<Mz>"] + ENERGIES,
                    "mag_config_every": 100},
        "mesh": {"filename": name + ".msh", "length_unit": 1e-9,
                 "volume_regions": {"disk": {
                     "Ms": 5.8e5, "Ae": 1.5e-11, "K": 8e5, "uk": list(n),
                     "DMI_interfacial": {"D": D_INTERF, "thickness": THICKNESS,
                                         "normal": list(normal_scale * n)},
                     "alpha_LLG": 0.3}}},
        "initial_magnetization": initial_function(R),
        "time_integration": {"min(dt)": 1e-18, "max(dt)": 1e-13},
    }


def read_evol(name):
    """columns of the evolution file, by name"""
    with open(name + ".evol") as f:
        data = np.loadtxt(f, comments="#", ndmin=2)
    return dict(zip(["t", "<Mx>", "<My>", "<Mz>"] + ENERGIES, data.T))


def read_sol(name, it):
    return np.loadtxt(f"{name}_iter{it}.sol", comments="#")[:, 1:4]


def skyrmion(p, m):
    """radius (m.n = 0), core m.n, wall m_r and m_phi, in the disk frame (axis e_z)"""
    r = np.hypot(p[:, 0], p[:, 1])
    er = p[:, :2] / np.maximum(r, 1e-15)[:, None]
    m_r = (m[:, :2] * er).sum(axis=1)
    m_phi = m[:, 1] * er[:, 0] - m[:, 0] * er[:, 1]
    edges = np.arange(0, RADIUS + 1e-9, 1e-9)
    ring = np.digitize(r, edges)
    rings = [k for k in range(1, len(edges)) if (ring == k).any()]
    rc = np.array([0.5 * (edges[k - 1] + edges[k]) for k in rings])
    profile = np.array([m[ring == k, 2].mean() for k in rings])
    k = np.where(np.diff(np.sign(profile)))[0][0]
    radius = rc[k] - profile[k] * (rc[k + 1] - rc[k]) / (profile[k + 1] - profile[k])
    wall = np.abs(m[:, 2]) < 0.5
    return radius, profile[0], m_r[wall].mean(), m_phi[wall].mean()


def main():
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    feellgood = sys.argv[1] if len(sys.argv) > 1 else "../../src/feellgood"
    R = rotation(AXIS, ANGLE)
    p = build_meshes(R)
    for name, rot, scale in [("reference", np.eye(3), 1.0), ("rotated", R, NORMAL_SCALE)]:
        with open(name + ".json", "w") as f:
            json.dump(settings(name, rot, scale), f, indent=4)
        print(f"running {name} ...", flush=True)
        subprocess.run([feellgood, name + ".json"], check=True, stdout=subprocess.DEVNULL)
    print(f"normal of the rotated run: {R @ [0, 0, 1]}")
    ok = True

    # initial states: node numbering and rotated initial function
    m0, m0_rot = read_sol("reference", 0), read_sol("rotated", 0)
    err = np.linalg.norm(m0_rot - m0 @ R.T, axis=1).max()
    print(f"initial state      max |m_rot - R m| = {err:.1e}  (tol {TOL_INIT:.0e})")
    ok = ok and err < TOL_INIT

    # energies at every saved time
    ev, ev_rot = read_evol("reference"), read_evol("rotated")
    n = min(len(ev["t"]), len(ev_rot["t"]))
    ok = ok and np.allclose(ev["t"][:n], ev_rot["t"][:n], rtol=0, atol=1e-16)
    for key in ENERGIES:
        rel = np.max(np.abs(ev_rot[key][:n] / ev[key][:n] - 1))
        print(f"{key:18s} max relative difference = {rel:.1e}  (tol {TOL_E:.0e})")
        ok = ok and rel < TOL_E

    # final magnetization, node by node
    it = max(int(f[len("reference_iter"):-4]) for f in os.listdir(".")
             if f.startswith("reference_iter") and f.endswith(".sol"))
    m, m_rot = read_sol("reference", it), read_sol("rotated", it)
    err = np.linalg.norm(m_rot - m @ R.T, axis=1)
    print(f"final state        max |m_rot - R m| = {err.max():.1e}, mean {err.mean():.1e}"
          f"  (tol {TOL_M:.0e})")
    ok = ok and err.max() < TOL_M

    # final skyrmion, each run in its own frame (m_rot @ R = R^T m_rot)
    s = skyrmion(p, m)
    s_rot = skyrmion(p, m_rot @ R)
    print("                   radius (nm)  core m.n   wall m_r   wall m_phi")
    for label, (rad, core, mr, mphi) in [("reference", s), ("rotated", s_rot)]:
        print(f"{label:18s} {rad * 1e9:10.3f}  {core:+.4f}   {mr:+.4f}   {mphi:+.1e}")
        ok = ok and mr < -0.9
    ok = ok and abs(s[0] - s_rot[0]) < TOL_R
    ok = ok and all(abs(a - b) < TOL_W for a, b in zip(s[1:], s_rot[1:]))

    print("OK" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
