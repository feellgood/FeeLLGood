# Bulk and interfacial Dzyaloshinskii-Moriya interaction in feeLLGood

This note describes the two Dzyaloshinskii-Moriya interaction (DMI) terms of feeLLGood: their
energy, their effective field, their finite element discretization, their implicit treatment in
the time scheme, the stabilization of the effective damping they require, and the computation of
their energy. All the formulas are given with the name of the function and the variable that
implement them.

## 1. Settings, outputs and code map

Both constants are material parameters of the volume regions (`mesh.volume_regions.<region>` in
the settings file), in J/m^2:

| Settings key | Member of `Tetra::prm` | Default | Evolution column |
|---|---|---|---|
| `DMI_bulk` | `DMI` | 0 | `E_DMI_bulk` |
| `DMI_interfacial` | `DMI_interf` | 0 | `E_DMI_interfacial` |

A region where a constant is zero skips all the computations of the corresponding term.
The interfacial DMI assumes that the interface normal is the $`z`$ axis.

| What | Bulk DMI | Interfacial DMI |
|---|---|---|
| Right-hand side `BE` | `Tet::DMI_bulk_BE` | `Tet::DMI_interf_BE` |
| Implicit matrix `AE` | `Tet::DMI_bulk_OffDiag` | `Tet::DMI_interf_OffDiag` |
| $`\mathbf{u}\cdot\mathbf{H}`$ | `Tet::calc_uH_DMI_bulk` | `Tet::calc_uH_DMI_interf` |
| Energy of a tetrahedron | `Tet::DMIBulkEnergy` | `Tet::DMIInterfEnergy` |
| Energy slot in `Fem::E` | `DMI_BULK` | `DMI_INTERFACIAL` |
| Unit tests | `tet_DMI_bulk_AE`, `tet_DMI_bulk_BE`, `tet_uH_DMI_bulk` (`ut_DMI.cpp`), `DMIBulkEnergy` (`ut_energy.cpp`) | `tet_DMI_interf_AE`, `tet_DMI_interf_BE`, `tet_uH_DMI_interf` (`ut_DMI.cpp`), `DMIInterfEnergy` (`ut_energy.cpp`) |

All these functions are in `src/tetra.cpp`. They are called from `Tet::integrales` (time step) and
`Fem::energy` (`src/energy.cpp`). The settings are read in `Settings::read` (`src/settings.cpp`) and
the evolution columns are written by `Fem::saver` (`src/save.cpp`).

## 2. Notation and time scheme

$`\mathbf{u}`$ is the reduced magnetization, $`M_s`$ the saturation magnetization,
$`J_s=\mu_0 M_s`$, $`A`$ the exchange constant. The effective field of a term of energy
$`E[\mathbf{u}]`$ is
```math
\mathbf{H} = -\frac{1}{\mu_0 M_s}\,\frac{\delta E}{\delta\mathbf{u}} .
```
In the code, the coefficients $`2A/(\mu_0 M_s)`$, $`2D_b/(\mu_0 M_s)`$ and $`2D_i/(\mu_0 M_s)`$
are `Abis`, `Dbis` and `Dbis_interf` (`Tet::integrales`).

### Finite elements

The magnetization is P1 on each tetrahedron: $`\mathbf{u}(\mathbf{x})=\sum_j a_j(\mathbf{x})\,\mathbf{u}_j`$,
where $`a_j`$ is the hat function of node $`j`$ ($`j=0\dots 3`$, `N` = 4) and $`\mathbf{u}_j`$ the
nodal value. In the code, at Gauss point `npi`, $`a_i`$ is `eigen_a(i,npi)` (or `a[i][npi]`),
$`\nabla a_i`$ is the row `da.row(i)` (constant on the element), and the weight is `weight[npi]`.
`Tet::interpolation` gives $`\mathbf{u}`$ at the Gauss points (`U`, one column per Gauss point)
and its derivatives `dUdx`, `dUdy`, `dUdz`, with `dUdx(d,npi)` $`=\partial_x u_d`$.

Since $`\mathbf{u}`$ is linear and $`\nabla\mathbf{u}`$ constant on the element, every DMI
energy density, right-hand side and matrix coefficient below is a polynomial of degree 1 in
$`\mathbf{x}`$. Hence both quadrature rules of feeLLGood (5 points, or 1 point at the barycentre
with `ONE_GAUSS_POINT`) integrate them exactly: the DMI terms do not depend on the quadrature.

The elementary arrays have the layout:
- `BE(d,i)`: equation of component $`d`$ of node $`i`$ (row $`d`$, column $`i`$);
- `AE(d*N+i, d'*N+j)`: coupling of component $`d`$ of node $`i`$ (test function) with component
  $`d'`$ of node $`j`$ (unknown).

### Time scheme

LLG is solved in reduced time with the θ-scheme of F. Alouges, E. Kritsikis, J. Steiner,
J.-C. Toussaint, _A convergent and precise finite element scheme for Landau–Lifschitz–Gilbert
equation_, Numer. Math. **128**(3), 407–430 (2014). At each step, the velocity $`\mathbf{v}`$,
tangent to $`\mathbf{u}^n`$ at the nodes, solves
```math
\int (\tilde\alpha\,\mathbf{v} + \mathbf{u}^n\times\mathbf{v})\cdot\mathbf{w}
 + \theta\,\delta t\,(1+R)\,a(\mathbf{v},\mathbf{w})
 = \int \mathbf{H}_{\rm eff}(\mathbf{u}^n)\cdot\mathbf{w}
 + \theta\,\delta t\int \mathbf{H}'_{\rm eff}(\mathbf{u}^n)[\mathbf{v}^{n-1}]\cdot\mathbf{w}
```
for every tangent test function $`\mathbf{w}`$, then
$`\mathbf{u}^{n+1}=(\mathbf{u}^n+\delta t\,\mathbf{v})/|\mathbf{u}^n+\delta t\,\mathbf{v}|`$.
The bilinear form $`a`$ gathers the terms treated implicitly. Their coefficient
$`\theta\,\delta t\,(1+R)`$ is `prm_t.get_prefactor()`, computed in `timing::set_dt`:
```math
\theta\,\delta t\,(1+R) = \theta\,\delta t\,\left(1+\tilde t\,|\ln\tilde t|\right),
\qquad \tilde t = \delta t/\tau_R ,
```
with $`\theta`$ = `THETA` = 0.5 (`config.h`) and $`\tau_R = 100\,\delta t_{\max}`$.

On element $`K`$, with $`\mathbf{w}=a_i\mathbf{e}_d`$, `BE(d,i)` receives
$`\int_K \mathbf{H}(\mathbf{u}^n)\cdot a_i\mathbf{e}_d`$. For a term derived from an energy, this
is $`-\frac{1}{\mu_0 M_s}\,\partial E_K/\partial u_{i,d}`$.

`AE` receives the implicit part. Both DMI fields are linear in $`\mathbf{u}`$, so the right-hand
side $`\mathbf{B}(\mathbf{u})`$ (vector of all the `BE(d,i)`) is linear in the nodal values:
```math
\mathbf{B}(\mathbf{u}^n+\theta\,\delta t\,\mathbf{v}) = \mathbf{B}(\mathbf{u}^n) + \theta\,\delta t\,\mathbf{B}(\mathbf{v}) .
```
The term $`\theta\,\delta t\,\mathbf{B}(\mathbf{v})`$, moved to the left-hand side with the factor
$`(1+R)`$, gives
```math
\mathtt{AE} \mathrel{+}= \theta\,\delta t\,(1+R)\,\mathbf{K},
\qquad
K_{(i,d),(j,d')} = -\frac{\partial B_{i,d}}{\partial u_{j,d'}}
 = \frac{1}{\mu_0 M_s}\,\frac{\partial^2 E_K}{\partial u_{i,d}\,\partial u_{j,d'}} .
```
$`\mathbf{K}`$ is the (symmetric) Hessian of the discrete energy. This is the same treatment as for
exchange; no second order term $`\mathbf{H}'[\mathbf{v}^{n-1}]`$ is added for the DMI.

`Tet::lumping` then adds the lumped mass terms $`\tilde\alpha\,\mathbf{v}`$ and
$`\mathbf{u}^n\times\mathbf{v}`$ and the implicit exchange, and the system is projected on the
tangent planes at the nodes: `Kp = Perm * P * AE * P.transpose()`, `Lp = Perm * P * BE`, where
the rows of `P` (`buildMatP`) are the nodal tangent vectors `ep`, `eq`.

## 3. Bulk DMI

### Energy and field

With $`D_b`$ = `DMI_bulk`, the energy density is
```math
e_b = -D_b\,\mathbf{u}\cdot(\nabla\times\mathbf{u}) .
\qquad (1)
```
The sign is opposite to the one found in most of the literature
($`e = D\,\mathbf{m}\cdot(\nabla\times\mathbf{m})`$, as in MuMax3, for instance): a given value of
`DMI_bulk` corresponds to the opposite value of $`D`$ in that convention.

Using the identity
```math
\mathbf{u}\cdot(\nabla\times\delta\mathbf{u}) = \delta\mathbf{u}\cdot(\nabla\times\mathbf{u})
+ \nabla\cdot(\delta\mathbf{u}\times\mathbf{u}),
```
the first variation of $`E_b=\int e_b`$ is
```math
\delta E_b = -2D_b\int_\Omega \delta\mathbf{u}\cdot(\nabla\times\mathbf{u})
 - D_b\oint_{\partial\Omega} \delta\mathbf{u}\cdot(\mathbf{u}\times\mathbf{n}) ,
```
hence the field and, combined with exchange ($`2A\oint\delta\mathbf{u}\cdot\partial_n\mathbf{u}`$),
the natural boundary condition:
```math
\mathbf{H}_b = \frac{2D_b}{\mu_0 M_s}\,\nabla\times\mathbf{u},
\qquad
2A\,\partial_n\mathbf{u} = D_b\,\mathbf{u}\times\mathbf{n}\quad\text{on }\partial\Omega .
\qquad (2)
```
The code never uses the field (2) to build the right-hand side (see section 5), only to compute
$`\mathbf{u}\cdot\mathbf{H}_b`$.

### Right-hand side

The discrete energy of the element is
$`E_K = -D_b\sum_g w_g\,\mathbf{u}_g\cdot(\nabla\times\mathbf{u})`$, with
$`\nabla\times\mathbf{u}=\sum_j\nabla a_j\times\mathbf{u}_j`$. Its derivative with respect to the
nodal vector $`\mathbf{u}_i`$ is
```math
\frac{\partial}{\partial\mathbf{u}_i}\big[\mathbf{u}\cdot(\nabla\times\mathbf{u})\big]
 = a_i\,\nabla\times\mathbf{u} + \mathbf{u}\times\nabla a_i ,
```
(the second term comes from $`\mathbf{u}\cdot(\nabla a_i\times\mathbf{u}_i) = \mathbf{u}_i\cdot(\mathbf{u}\times\nabla a_i)`$), so
```math
\mathbf{B}_i = \frac{D_b}{\mu_0 M_s}\sum_g w_g\,\big[a_i\,\nabla\times\mathbf{u} + \mathbf{u}\times\nabla a_i\big]_g .
\qquad (3)
```
This is the weak form
```math
\int\mathbf{H}_b\cdot\mathbf{w} \simeq \frac{D_b}{\mu_0 M_s}\int\big[\mathbf{w}\cdot(\nabla\times\mathbf{u})+\mathbf{u}\cdot(\nabla\times\mathbf{w})\big]
```
with $`\mathbf{w}=a_i\mathbf{e}_d`$, obtained from (2) by integration by parts without its
boundary term (see section 5). Implementation (`Tet::DMI_bulk_BE`, called with
`cst = 0.5*Dbis` $`=D_b/(\mu_0 M_s)`$, and `rot_U` from `Tet::rot_U`):
```cpp
BE.col(i) += c_w *(ai*rot_U.col(npi) + U.col(npi).cross(da.row(i)));   // c_w = cst*weight[npi]
```

### Implicit matrix

Differentiating (3) with respect to $`\mathbf{u}_j`$, with $`[\mathbf{g}]_\times`$ the matrix of
$`\mathbf{x}\mapsto\mathbf{g}\times\mathbf{x}`$:
```math
\frac{\partial\mathbf{B}_i}{\partial\mathbf{u}_j} = \frac{D_b}{\mu_0 M_s}\sum_g w_g\,
 \big[a_i\nabla a_j - a_j\nabla a_i\big]_\times ,
\qquad
\mathbf{K}_{ij} = -\frac{\partial\mathbf{B}_i}{\partial\mathbf{u}_j}
 = -\frac{D_b}{\mu_0 M_s}\sum_g w_g\,[\mathbf{g}_{ij}]_\times ,
\qquad \mathbf{g}_{ij} = a_i\nabla a_j - a_j\nabla a_i .
\qquad (4)
```
Since $`\mathbf{g}_{ji}=-\mathbf{g}_{ij}`$ and $`[\mathbf{g}]_\times^T=-[\mathbf{g}]_\times`$,
$`\mathbf{K}_{ji}=\mathbf{K}_{ij}^T`$: $`\mathbf{K}`$ is symmetric, and
$`\mathbf{K}_{ii}=0`$. Implementation (`Tet::DMI_bulk_OffDiag`, called with `Dbis`):
`cst = prefactor*0.5*Dbis`, `D` is `cst*weight(npi)` times $`-\mathbf{g}_{ij}`$, and the six
off-diagonal entries of $`[\mathtt{D}]_\times`$ are added to the $`3\times 3`$ block $`(i,j)`$:
```cpp
AE(  N+i, 2*N+j) -= D[IDX_X];   AE(2*N+i,   N+j) += D[IDX_X];
AE(    i, 2*N+j) += D[IDX_Y];   AE(2*N+i,     j) -= D[IDX_Y];
AE(    i,   N+j) -= D[IDX_Z];   AE(  N+i,     j) += D[IDX_Z];
```

### u·H and energy

`Tet::calc_uH_DMI_bulk(Dbis, U, rot_U)` returns, at each Gauss point,
```math
\mathbf{u}\cdot\mathbf{H}_b = \frac{2D_b}{\mu_0 M_s}\,\mathbf{u}\cdot(\nabla\times\mathbf{u}) = -\frac{2e_b}{\mu_0 M_s} .
```
`Tet::DMIBulkEnergy` reuses it with `Dbis` replaced by $`D_b`$:
`-weight.dot(calc_uH_DMI_bulk(param.DMI, u, rot_u))` $`=\sum_g w_g\,e_b`$.

## 4. Interfacial DMI

### Energy and field

With $`D_i`$ = `DMI_interfacial` and the interface normal along $`z`$, only the in-plane
derivatives $`\partial_x`$, $`\partial_y`$ contribute. Let
$`\nabla_\parallel = (\partial_x,\partial_y,0)`$ and
$`\nabla_\parallel\cdot\mathbf{u}=\partial_x u_x+\partial_y u_y`$. The energy density is
```math
e_i = D_i\,\big(\mathbf{u}\cdot\nabla_\parallel u_z - u_z\,\nabla_\parallel\cdot\mathbf{u}\big)
    = D_i\,\big(u_x\,\partial_x u_z + u_y\,\partial_y u_z - u_z\,(\partial_x u_x+\partial_y u_y)\big).
\qquad (5)
```
Here again, the sign is opposite to the usual one
($`e = D\,(m_z\nabla\cdot\mathbf{m}-(\mathbf{m}\cdot\nabla)m_z)`$, as in MuMax3).
With a positive `DMI_interfacial`, a Néel skyrmion whose core points along $`-z`$ in a $`+z`$
background has its in-plane magnetization pointing towards its centre
(`examples/example9.py`).

Integrating by parts the terms that contain derivatives of $`\delta\mathbf{u}`$
($`\mathbf{n}_\parallel=(n_x,n_y,0)`$):
```math
\delta E_i = 2D_i\int_\Omega \big(\delta\mathbf{u}\cdot\nabla_\parallel u_z - \delta u_z\,\nabla_\parallel\cdot\mathbf{u}\big)
 + D_i\oint_{\partial\Omega} \big((\mathbf{u}\cdot\mathbf{n}_\parallel)\,\delta u_z - u_z\,(\delta\mathbf{u}\cdot\mathbf{n}_\parallel)\big),
```
hence
```math
\mathbf{H}_i = -\frac{2D_i}{\mu_0 M_s}\,\big(\nabla_\parallel u_z - (\nabla_\parallel\cdot\mathbf{u})\,\mathbf{e}_z\big),
\qquad
2A\,\partial_n\mathbf{u} = D_i\,\big(u_z\,\mathbf{n}_\parallel - (\mathbf{u}\cdot\mathbf{n}_\parallel)\,\mathbf{e}_z\big)\quad\text{on }\partial\Omega .
\qquad (6)
```
The boundary condition (6) cants the magnetization at the edges of the sample. On the top and
bottom faces ($`\mathbf{n}_\parallel=0`$), it reduces to $`\partial_n\mathbf{u}=0`$.

### Right-hand side

With $`f = u_x\partial_x u_z + u_y\partial_y u_z - u_z(\partial_x u_x+\partial_y u_y)`$ and
$`E_K = D_i\sum_g w_g f_g`$, the derivatives with respect to the nodal components are
```math
\frac{\partial f}{\partial u_{i,x}} = a_i\,\partial_x u_z - u_z\,\partial_x a_i ,\qquad
\frac{\partial f}{\partial u_{i,y}} = a_i\,\partial_y u_z - u_z\,\partial_y a_i ,\qquad
\frac{\partial f}{\partial u_{i,z}} = u_x\,\partial_x a_i + u_y\,\partial_y a_i - a_i\,\nabla_\parallel\cdot\mathbf{u} ,
```
so that
```math
\begin{aligned}
B_{i,x} &= \frac{D_i}{\mu_0 M_s}\sum_g w_g\,\big(u_z\,\partial_x a_i - a_i\,\partial_x u_z\big),\\
B_{i,y} &= \frac{D_i}{\mu_0 M_s}\sum_g w_g\,\big(u_z\,\partial_y a_i - a_i\,\partial_y u_z\big),\\
B_{i,z} &= \frac{D_i}{\mu_0 M_s}\sum_g w_g\,\big(a_i\,\nabla_\parallel\cdot\mathbf{u} - u_x\,\partial_x a_i - u_y\,\partial_y a_i\big).
\end{aligned}
\qquad (7)
```
This is the weak form
```math
\int\mathbf{H}_i\cdot\mathbf{w} \simeq \frac{D_i}{\mu_0 M_s}\int\big[(w_z\,\nabla_\parallel\cdot\mathbf{u} - \mathbf{w}\cdot\nabla_\parallel u_z)
+ (u_z\,\nabla_\parallel\cdot\mathbf{w} - \mathbf{u}\cdot\nabla_\parallel w_z)\big]
```
with $`\mathbf{w}=a_i\mathbf{e}_d`$, obtained from (6) by integration by parts without its
boundary term (see section 5).
Implementation (`Tet::DMI_interf_BE`, called with `cst = 0.5*Dbis_interf` $`=D_i/(\mu_0 M_s)`$):
```cpp
BE(IDX_X,i) += c_w*(dai_dx*uz - ai*dUdx(IDX_Z,npi));
BE(IDX_Y,i) += c_w*(dai_dy*uz - ai*dUdy(IDX_Z,npi));
BE(IDX_Z,i) += c_w*(ai*div_u - dai_dx*U(IDX_X,npi) - dai_dy*U(IDX_Y,npi));
```

### Implicit matrix

Differentiating (7): $`B_{i,x}`$ and $`B_{i,y}`$ depend only on the $`z`$ components, and
$`B_{i,z}`$ only on the $`x`$ and $`y`$ components. With
$`\mathbf{g}_{ij} = a_i\nabla a_j - a_j\nabla a_i`$ as in (4),
```math
K_{(i,x),(j,z)} = \frac{D_i}{\mu_0 M_s}\sum_g w_g\,g_{ij,x},\quad
K_{(i,y),(j,z)} = \frac{D_i}{\mu_0 M_s}\sum_g w_g\,g_{ij,y},\quad
K_{(i,z),(j,x)} = -\frac{D_i}{\mu_0 M_s}\sum_g w_g\,g_{ij,x},\quad
K_{(i,z),(j,y)} = -\frac{D_i}{\mu_0 M_s}\sum_g w_g\,g_{ij,y},
```
all the other entries being zero. In compact form, $`\mathbf{K}_{ij} = \frac{D_i}{\mu_0 M_s}\sum_g w_g\,[\mathbf{e}_z\times\mathbf{g}_{ij}]_\times`$,
to be compared with $`-\frac{D_b}{\mu_0 M_s}\sum_g w_g\,[\mathbf{g}_{ij}]_\times`$ for the bulk DMI (4).
$`\mathbf{K}`$ is symmetric for the same reason. Implementation
(`Tet::DMI_interf_OffDiag`, called with `Dbis_interf`): `cst = prefactor*0.5*Dbis_interf`,
`c = cst*weight(npi)`, and
```cpp
const double Dx = c*(ai*da(j,IDX_X) - da(i,IDX_X)*aj);   // c * g_ij,x
const double Dy = c*(ai*da(j,IDX_Y) - da(i,IDX_Y)*aj);   // c * g_ij,y
AE(    i, 2*N+j) += Dx;
AE(  N+i, 2*N+j) += Dy;
AE(2*N+i,     j) -= Dx;
AE(2*N+i,   N+j) -= Dy;
```

### u·H and energy

`Tet::calc_uH_DMI_interf(Dbis, U, dUdx, dUdy)` returns
```math
\mathbf{u}\cdot\mathbf{H}_i = \frac{2D_i}{\mu_0 M_s}\big(u_z\,\nabla_\parallel\cdot\mathbf{u} - \mathbf{u}\cdot\nabla_\parallel u_z\big) = -\frac{2e_i}{\mu_0 M_s},
```
and `Tet::DMIInterfEnergy` computes `-weight.dot(calc_uH_DMI_interf(param.DMI_interf, u, dudx, dudy))`
$`=\sum_g w_g\,e_i`$.

## 5. Why the right-hand side is the derivative of the discrete energy

For both terms, `BE` is minus the exact gradient of the discrete energy $`E_K`$, divided by
$`\mu_0 M_s`$. The right-hand side is not obtained by testing the strong field (2) or (6) against
$`a_i`$. This choice has three consequences:

- **No surface term.** The weak forms (3) and (7) contain derivatives of the test function. They
  are valid without any integration by parts, so no integral over $`\partial\Omega`$ is needed. The
  natural boundary conditions (2) and (6), combined with exchange, are satisfied weakly by the
  finite element solution, like $`\partial_n\mathbf{u}=0`$ for exchange alone.
- **Energy consistency.** The field derives from the energy that is computed and saved. Without
  spin-transfer torque and with a constant applied field, the scheme therefore decreases the
  computed energy, up to the time discretization error.
- **Simple identities**, checked by the unit tests (see below).

$`E_K`$ is a homogeneous quadratic form of the nodal values. By Euler's identity
$`\sum_i\mathbf{u}_i\cdot\partial E_K/\partial\mathbf{u}_i = 2E_K`$, so
```math
E_K = -\frac{\mu_0 M_s}{2}\sum_i \mathbf{u}_i\cdot\mathbf{B}_i .
```
Since $`\mathbf{B}`$ is linear and $`\mathbf{K}`$ is minus its derivative,
$`\mathbf{B}(\mathbf{u}) = -\mathbf{K}\,\mathbf{u}`$, i.e. `BE = -AE*u/prefactor`
for the DMI contributions alone.

The contribution $`\mathbf{u}\cdot\mathbf{H}`$ used by the effective damping is computed from the
strong fields (2) and (6) at the Gauss points. It satisfies
$`\mathbf{u}\cdot\mathbf{H}=-2e/(\mu_0 M_s)`$ pointwise.

## 6. Stabilization of the effective damping

### What the code does

In `Tet::integrales`:
```cpp
const double safety_factor = 1.1;
const double lambda = safety_factor*0.5*(sq(param.DMI) + sq(param.DMI_interf))/sq(param.A);
...
Eigen::Matrix<double,NPI,1> uHeff = -Abis *( dUdx.colwise().squaredNorm()
        + dUdy.colwise().squaredNorm() + dUdz.colwise().squaredNorm());   // exchange
uHeff.array() += -Abis*lambda;
...
if (lambda != 0)
    { a_eff.array() += Abis*lambda*prm_t.get_prefactor(); }
...  // DMI contributions to uHeff, AE, BE
a_eff += prm_t.get_alpha_eff<NPI>(alpha, uHeff);
lumping(a_eff, prm_t.get_prefactor() * Abis, AE);
```
that is,
```math
\lambda = 1.1\,\frac{D_b^2+D_i^2}{2A^2}
\qquad (8)
```
in m^-2. $`\lambda`$ is zero without DMI, and all the corresponding operations then add zero.

### Interpretation: a constant energy

Consider the energy $`E_\lambda = \int A\lambda\,|\mathbf{u}|^2`$. It is constant on the unit
sphere, so it does not change the physics. Its field
$`\mathbf{H}_\lambda = -\frac{2A\lambda}{\mu_0 M_s}\,\mathbf{u}`$ is parallel to $`\mathbf{u}`$
and exerts no torque. Its right-hand side is dropped, since it is normal to the tangent planes
(up to interpolation). The two lines above are its other two contributions:

- **to $`\mathbf{u}\cdot\mathbf{H}_{\rm eff}`$:** $`\mathbf{u}\cdot\mathbf{H}_\lambda = -\frac{2A}{\mu_0 M_s}\lambda`$
  (`-Abis*lambda`). It amounts to replacing $`|\nabla\mathbf{u}|^2`$ by $`|\nabla\mathbf{u}|^2+\lambda`$
  in the exchange contribution;
- **to the implicit operator:** $`\mathbf{H}_\lambda`$ is linear in $`\mathbf{u}`$ and is
  treated like exchange. Its implicit part $`\theta\,\delta t\,(1+R)\,\frac{2A\lambda}{\mu_0 M_s}\int\mathbf{v}\cdot\mathbf{w}`$
  is a mass term. It is added, lumped, to the diagonal of `AE` through `a_eff`
  (`Abis*lambda*prefactor`): `Tet::lumping` multiplies `a_eff` by $`\sum_g w_g a_i = \int_K a_i`$.

### Why this value of λ

The implicit bilinear form of exchange, DMI and $`E_\lambda`$ is, up to the factor
$`2/(\mu_0 M_s)`$,
```math
a(\mathbf{v},\mathbf{v}) \propto \int \big(A\,|\nabla\mathbf{v}|^2 + e_b(\mathbf{v}) + e_i(\mathbf{v}) + A\lambda\,|\mathbf{v}|^2\big),
```
where $`e_b(\mathbf{v})`$ and $`e_i(\mathbf{v})`$ are the densities (1) and (5) evaluated on
$`\mathbf{v}`$. Exchange alone is positive, but the DMI densities have no sign: without
$`\lambda`$, the form can be negative and the implicit operator is not positive definite.
$`\lambda`$ restores positivity, thanks to the pointwise bound
```math
|e_b(\mathbf{v}) + e_i(\mathbf{v})| \le \sqrt{2\,(D_b^2+D_i^2)}\;|\mathbf{v}|\,|\nabla\mathbf{v}|
\qquad (9)
```
for any vector field $`\mathbf{v}`$, with $`|\nabla\mathbf{v}|^2=\sum_{k,d}(\partial_k v_d)^2`$.

**Proof of (9).** $`e_b+e_i = \mathbf{v}\cdot\mathbf{q}`$ with
$`\mathbf{q} = -D_b\,\nabla\times\mathbf{v} + D_i\,(\partial_x v_z,\ \partial_y v_z,\ -\partial_x v_x-\partial_y v_y)`$,
so $`|e_b+e_i|\le|\mathbf{v}|\,|\mathbf{q}|`$. The components of $`\mathbf{q}`$ are
```math
\begin{aligned}
q_x &= D_b\,\partial_z v_y + \big(D_i\,\partial_x v_z - D_b\,\partial_y v_z\big),\\
q_y &= -D_b\,\partial_z v_x + \big(D_b\,\partial_x v_z + D_i\,\partial_y v_z\big),\\
q_z &= -D_b\,(\partial_x v_y - \partial_y v_x) - D_i\,(\partial_x v_x + \partial_y v_y).
\end{aligned}
```
The two terms in parentheses form a rotation of $`(\partial_x v_z,\partial_y v_z)`$ scaled by
$`\sqrt{D_b^2+D_i^2}`$. With $`(a+b)^2\le 2a^2+2b^2`$,
```math
q_x^2+q_y^2 \le 2D_b^2\,\big((\partial_z v_x)^2+(\partial_z v_y)^2\big) + 2\,(D_b^2+D_i^2)\,\big((\partial_x v_z)^2+(\partial_y v_z)^2\big),
```
and, by the Cauchy-Schwarz inequality,
```math
q_z^2 \le 2\,(D_b^2+D_i^2)\,\big((\partial_x v_x)^2+(\partial_y v_y)^2+(\partial_x v_y)^2+(\partial_y v_x)^2\big).
```
These three groups of derivatives are disjoint, so
$`|\mathbf{q}|^2\le 2\,(D_b^2+D_i^2)\,|\nabla\mathbf{v}|^2`$. The bound is sharp. For instance,
with $`\mathbf{v}`$ along $`\mathbf{e}_z`$ at a point, $`\partial_x v_y=-\partial_y v_x\propto -D_b`$
and $`\partial_x v_x=\partial_y v_y\propto -D_i`$, all the other derivatives being zero, there is
equality. (A numerical maximization over all directions of $`\mathbf{v}`$ gives the same constant.) ∎

With (9) and $`c=\sqrt{2(D_b^2+D_i^2)}`$, the integrand is bounded below by the quadratic form
$`A\,|\nabla\mathbf{v}|^2 - c\,|\mathbf{v}|\,|\nabla\mathbf{v}| + A\lambda\,|\mathbf{v}|^2`$.
This form is nonnegative for all $`|\mathbf{v}|`$, $`|\nabla\mathbf{v}|`$ if and only if
$`c^2\le 4A^2\lambda`$, i.e.
```math
\lambda \ge \frac{D_b^2+D_i^2}{2A^2} .
```
Formula (8) is this threshold with a 10% margin.

The discrete form satisfies the same bound:
- exchange and DMI are integrated exactly (section 2);
- the $`\lambda`$ term is lumped, and on a P1 tetrahedron the lumped mass matrix
  ($`V/4`$ on the diagonal) minus the consistent one ($`V(1+\delta_{ij})/20`$) is positive
  semidefinite, so lumping can only increase $`\int|\mathbf{v}|^2`$.

The same quantity appears in $`\mathbf{u}\cdot\mathbf{H}_{\rm eff}`$: the exchange, DMI and
$`\lambda`$ contributions sum to
$`-\frac{2}{\mu_0 M_s}\big(A|\nabla\mathbf{u}|^2 + e_b + e_i + A\lambda\big)\le 0`$.
The DMI therefore cannot make this part of $`\mathbf{u}\cdot\mathbf{H}_{\rm eff}`$ positive.
This sum is what `timing::get_alpha_eff` uses, with the other fields, to compute
$`\tilde\alpha`$.

## 7. Energy and outputs

`Fem::energy` (`src/energy.cpp`) loops over the magnetic tetrahedra. It interpolates the
magnetization of the new step (`Nodes::get_u<NEXT>`) and accumulates:
```cpp
if (param.DMI != 0.0)
    { rot_u = te.rot_U(dudx, dudy, dudz);
      E[DMI_BULK] += te.DMIBulkEnergy(param, u, rot_u); }
if (param.DMI_interf != 0.0)
    { E[DMI_INTERFACIAL] += te.DMIInterfEnergy(param, u, dudx, dudy); }
```
`E` has `NB_ENERGY_TERMS` = 6 slots (`src/fem.h`), and `Etot` is their sum. The DMI energies are
therefore included in `E_tot`. `Fem::saver` writes `E[DMI_BULK]` and `E[DMI_INTERFACIAL]` for the
columns `E_DMI_bulk` and `E_DMI_interfacial`.

## 8. Tests and validation

The unit tests use random magnetizations on a reference tetrahedron:
- `ut_DMI.cpp`:
  - `tet_DMI_bulk_AE`, `tet_DMI_bulk_BE`, `tet_uH_DMI_bulk`, and their interfacial counterparts,
    compare `AE`, `BE` and $`\mathbf{u}\cdot\mathbf{H}`$ with independent term-by-term expressions
    of (3), (4), (7) and of the interfacial matrix;
  - `tet_DMI_interf_BE` also checks `BE = -AE*u/prefactor`.
- `ut_energy.cpp`:
  - `DMIBulkEnergy` checks the bulk energy density;
  - `DMIInterfEnergy` checks the interfacial density, and
    $`E_K=-\frac{\mu_0 M_s}{2}\sum_i\mathbf{u}_i\cdot\mathbf{B}_i`$, which ties the sign of the
    field to the sign of the energy.

  The terms of these quantities cancel each other. The interfacial tests therefore compare the
  rounding errors with the magnitude of the terms, not of the result.

`examples/example9.py` relaxes a Néel skyrmion in a disk 80 nm in diameter and 2 nm thick
(gmsh cylinder extruded in 2 layers, mesh size 2 nm). Parameters: $`M_s`$ = 5.8e5 A/m,
$`A`$ = 1.5e-11 J/m, $`K`$ = 8e5 J/m^3 along $`z`$, $`D_i`$ = 3e-3 J/m^2, $`\alpha`$ = 0.3.
The total energy decreases monotonically, and the skyrmion reaches its equilibrium radius within
100 ps.

The same disk, meshed by a gmsh cylinder with an unstructured mesh of size 2 nm (a single layer of
tetrahedra through the thickness), was also relaxed for 200 ps from a skyrmion of the opposite
chirality, which reverses during the relaxation. An independent implementation of the interfacial
DMI agrees with feeLLGood to a relative difference of about 1e-7 on $`\langle M_z\rangle`$ and on
every energy term.

## 9. Limitations

- The interfacial DMI has a fixed normal $`\mathbf{e}_z`$. A sample whose interface is not normal to
  $`z`$ must be meshed in a rotated frame.
- Both DMI are volume terms, with constant coefficients in each region. There is no DMI between
  regions, and no surface DMI on a mesh surface.
- Both sign conventions, (1) and (5), are opposite to the most common ones. To use a value of
  $`D`$ from the literature, change its sign.
