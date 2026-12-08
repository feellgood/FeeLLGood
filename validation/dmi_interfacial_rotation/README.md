# Interfacial DMI with an oblique interface normal

`dmi_rotation.py` checks the interfacial DMI with an arbitrary interface normal (key
`DMI_interfacial`: `D`, `thickness`, `normal`; `dev-notes/dmi.md`, section 4). The energy
density $`e_i = (D/t)\,\big(\mathbf{u}\cdot\nabla(\mathbf{u}\cdot\mathbf{n}) - (\mathbf{u}\cdot\mathbf{n})\,\nabla\cdot\mathbf{u}\big)`$
is invariant when the sample, the magnetization and the normal $`\mathbf{n}`$ are rotated
together: a relaxation in a rotated frame must give the rotated result.

The sample is the Néel skyrmion of `examples/example9.py`: a disk 80 nm in diameter and 2 nm thick
(2 structured layers, mesh size 2 nm), $`M_s`$ = 5.8e5 A/m, $`A`$ = 1.5e-11 J/m,
$`K`$ = 8e5 J/m^3 along the normal, `D` = 6e-12 J/m, `thickness` = 2 nm ($`D/t`$ = 3 mJ/m^2),
$`\alpha`$ = 0.3. The initial state is a Néel skyrmion of radius 10 nm, with its core along
$`-\mathbf{n}`$ and its in-plane magnetization pointing towards the center, the chirality favored
by $`D > 0`$. The magnetization relaxes during 100 ps.

Two runs:
- **reference**: disk axis and normal along $`z`$;
- **rotated**: mesh nodes $`\mathbf{p}\to R\,\mathbf{p}`$, initial magnetization
  $`\mathbf{m}(\mathbf{p})\to R\,\mathbf{m}(R^T\mathbf{p})`$, `uk` = $`R\,\mathbf{e}_z`$ and
  `normal` = $`2.5\,R\,\mathbf{e}_z`$, with $`R`$ the rotation of 0.7 rad about $`(1,2,3)`$.
  The normal is oblique, $`(0.395, -0.071, 0.916)`$, and is given with norm 2.5 to check that the
  settings reader normalizes it.

The rotated mesh keeps the node numbering, so the magnetizations are compared node by node.

## Checks

| Quantity | Tolerance |
|---|---|
| initial states, $`\max\lvert\mathbf{m}_{\rm rot} - R\,\mathbf{m}\rvert`$ (node numbering, rotated initial function) | 1e-7 |
| each energy term (`E_ex`, `E_aniso`, `E_demag`, `E_DMI_interfacial`, `E_tot`) at every saved time, relative | 5e-4 |
| final state, $`\max\lvert\mathbf{m}_{\rm rot} - R\,\mathbf{m}\rvert`$ over the nodes | 2e-3 |
| skyrmion radius ($`\mathbf{m}\cdot\mathbf{n}=0`$, from $`\mathbf{m}\cdot\mathbf{n}`$ averaged in 1 nm rings) | 0.05 nm |
| core $`\mathbf{m}\cdot\mathbf{n}`$, mean $`m_r`$ and $`m_\varphi`$ in the wall ($`\lvert\mathbf{m}\cdot\mathbf{n}\rvert<0.5`$) | 1e-3 |
| Néel wall pointing towards the center in both runs | $`m_r < -0.9`$ |

The skyrmion of each run is analyzed in its own disk frame (axis $`\mathbf{n}`$).

The demagnetizing field is not exactly invariant under a rotation of the mesh: `E_demag` already
differs by about 1e-5 after the first step. Together with the adaptive time step, this sets the
size of the differences. An error in the interfacial DMI (sign, missing or wrong component, normal
not normalized) gives differences of order 1 on $`m_r`$, on the radius or on
`E_DMI_interfacial`.

## Usage

```
./dmi_rotation.py [path to feellgood]    # default ../../src/feellgood
```
The script needs a python with the `gmsh` module, which builds both meshes. Each run takes about
3 min on 8 cores. The exit status is 0 if all the checks pass.

## Results (branch DMI_interfacial)

```
initial state      max |m_rot - R m| = 1.2e-08  (tol 1e-07)
E_ex               max relative difference = 4.5e-05  (tol 5e-04)
E_aniso            max relative difference = 1.5e-05  (tol 5e-04)
E_demag            max relative difference = 1.4e-05  (tol 5e-04)
E_DMI_interfacial  max relative difference = 8.6e-05  (tol 5e-04)
E_tot              max relative difference = 5.6e-06  (tol 5e-04)
final state        max |m_rot - R m| = 3.4e-04, mean 3.3e-05  (tol 2e-03)
                   radius (nm)  core m.n   wall m_r   wall m_phi
reference               6.817  -0.9959   -0.9511   -8.1e-04
rotated                 6.819  -0.9959   -0.9511   -8.1e-04
OK
```
The skyrmion shrinks from 10 nm to 6.8 nm in both runs, with the same chirality: a Néel wall
($`m_\varphi\approx 0`$) pointing towards the center.
