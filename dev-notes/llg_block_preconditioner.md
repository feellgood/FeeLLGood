# Block preconditioner of the LLG solver

The linear system of the LLG equation has two unknowns per node, the components of
$\mathbf{v} = \partial\mathbf{u}/\partial t$ in the tangent plane. The diagonal of its matrix only
holds the precession term. With a large time step or small elements, the exchange term, which is
off-diagonal, is much larger: the diagonal (Jacobi) preconditioner misses it, and the stabilised
biconjugate gradient (BiCGStab) needs hundreds of iterations, or fails. The preconditioner is
therefore the inverse of the $2\times2$ block of every node (block Jacobi). The same class is used
for the [spin accumulation](spin_accumulation_block_preconditioner.md), with $3\times3$ blocks.

## Discrete system

`Tet::integrales` (`src/tetra.cpp`) builds the matrix of the bilinear form
```math
\int \alpha_{\text{eff}}\,\mathbf{v}\cdot\mathbf{w} + \int (\mathbf{u}\times\mathbf{v})\cdot\mathbf{w}
 + s\,M_s\,l_{ex}^2 \int \nabla\mathbf{v}:\nabla\mathbf{w} ,
\qquad l_{ex}^2 = \frac{2A}{\mu_0 M_s^2} ,
```
where $\mathbf{u}$ is the reduced magnetization and $s \approx \theta \gamma_0 \delta t$ the
implicit part of the time step ($\theta = 1/2$; `timing::get_prefactor()` adds a small correction).
The first two terms are lumped (mass concentrated on the nodes). The DMI adds terms between
different nodes only. Define, for every node $i$ of shape function $a_i$,
```math
m_i = \int a_i ,\qquad
d_i = \int \alpha_{\text{eff}}\,a_i + s\,M_s\,l_{ex}^2 \int |\nabla a_i|^2 .
```
Let $(\mathbf{e}_p, \mathbf{e}_q)$ be the orthonormal basis of the tangent plane of the node, with
$\mathbf{e}_q = \mathbf{u}\times\mathbf{e}_p$. The unknowns of node $i$ are $(v_p, v_q)$, and its
rows are the projections on $\mathbf{e}_q$, then $\mathbf{e}_p$ (permutation `Perm`). The block of
the node is
```math
B_i = \begin{pmatrix} m_i & d_i\\ d_i & -m_i \end{pmatrix} ,
\qquad B_i^2 = (m_i^2 + d_i^2)\,\mathrm{I}_2 ,
\qquad B_i^{-1} = \frac{B_i}{m_i^2 + d_i^2} .
```

## Why the diagonal is not enough

The diagonal of the matrix is $\pm m_i$: the Jacobi preconditioner ignores $d_i$. The block scaled
by its diagonal has the eigenvalues $1 \pm \mathrm{i} d_i/m_i$, with
```math
\frac{d_i}{m_i} \approx \alpha + \theta\,\gamma_0 M_s\,\delta t\;
   l_{ex}^2\,\frac{\int|\nabla a_i|^2}{\int a_i} ,
\qquad \frac{\int|\nabla a_i|^2}{\int a_i} \sim \frac{1}{h^2}
```
for a mesh size $h$. In permalloy ($`M_s = 8\times10^5`$ A/m, $`A = 1.3\times10^{-11}`$ J/m), with
$h = 2$ nm and $\delta t = 5$ ps, this ratio is of order 20: the spectrum spreads along the
imaginary axis and BiCGStab converges slowly. After `MAXITER` iterations, the solve is a failure: the time
step is rejected, and done again with a smaller $\delta t$.

The inverse of $B_i$ takes both terms into account, whichever dominates. It is never singular on a
magnetic node, since $\det B_i = -(m_i^2 + d_i^2)$ and $m_i$ is positive. What remains is the exchange
between neighbouring nodes, the conditioning of which still degrades as $\delta t/h^2$ increases.

## Implementation

- `algebra::BlockDiagPrecond<2>` (`src/algebra/block_precond.h`) reads the four coefficients of each
  block in the assembled matrix, and inverts them. It does not use the formula above. The blocks are
  rebuilt at every solve. Nodes are independent: the inversion and the application are parallel.
- `LinAlgebra::solve` (`src/solver.cpp`) passes it to `algebra::bicg_dir_prec`.
- The nodes outside the magnetic regions are Dirichlet nodes ($\mathbf{v} = 0$): their block is
  replaced by the identity.

## Results

The iterations are those of the successful solves. `max(dt)` is 5 ps unless stated otherwise, and
the tolerance of the solver is 1e-6.

### Thin slab

Slab of 500 nm x 125 nm x 3 nm of the NIST standard problem #4, meshed by `meshMaker.Cuboid`, under
its second field, (-35.5, -6.3, 0) mT.

**Reversal.** `Cuboid([-250, -62.5, -1.5], [250, 62.5, 1.5], 250, 63, 2)`, 48192 nodes,
$\alpha = 0.02$, 200 ps from a state relaxed during 0.5 ns. The magnetization reverses at 137 ps.

| preconditioner | iterations, mean | max | failures | solver, mean | time step, mean |
|---|---|---|---|---|---|
| diagonal | 101 | 699 | 5 or 6 of 433 | 192 ms | 0.56 s |
| $2\times2$ blocks | 15 | 60 | 0 of 414 | 31 ms | 0.39 s |

**Mesh size.** First 10 ps from
$\mathbf{u} \propto (1, 0.6\tanh(x/100\text{ nm}) + 0.1, 0.05)$. The time step never exceeds
0.5 ps, the period of the outputs.

| `Cuboid` divisions | nodes | $\alpha$ | iterations, diagonal | blocks | failures, diagonal | blocks | solver, diagonal | blocks | time step, diagonal | blocks |
|---|---|---|---|---|---|---|---|---|---|---|
| 250, 63, 2 | 48192 | 1 | 36 | 3.9 | 0 | 0 | 72 ms | 11 ms | 0.46 s | 0.40 s |
| 250, 63, 2 | 48192 | 0.02 | 40 | 10 | 0 | 0 | 79 ms | 22 ms | 0.47 s | 0.42 s |
| 400, 100, 3 | 162004 | 1 | 113 | 6.0 | 2 | 0 | 1.03 s | 61 ms | 2.41 s | 1.25 s |
| 400, 100, 3 | 162004 | 0.02 | 144 | 23 | 2 | 0 | 1.31 s | 0.21 s | 2.71 s | 1.41 s |
| 600, 150, 4 | 453755 | 1 | 215 | 9.0 | 4 | 0 | 5.2 s | 0.23 s | 9.2 s | 3.4 s |
| 600, 150, 4 | 453755 | 0.02 | 239 | 45 | 7 | 0 | 5.7 s | 1.0 s | 10.0 s | 4.2 s |

The number of iterations still increases when the mesh is refined, as expected: the coupling between
nodes is not preconditioned. The gain in total time is larger than in time per step on the two
finest meshes, as the failures of the diagonal also reduce the time step (up to 90 steps instead
of 52).

Measured on two Xeon Platinum 8352Y (32 cores each): one processor per version, each case run twice
with the processors exchanged, mean of the two runs (a single run for the finest mesh).

### DMI, non-magnetic region

| case | `max(dt)` | iterations, diagonal | blocks | failures, diagonal | blocks | max deviation of $\langle\mathbf{u}\rangle$ |
|---|---|---|---|---|---|---|
| interfacial DMI | 0.1 ps | 35 | 7.5 | 0 of 252 | 0 of 252 | 2e-8 |
| interfacial DMI | 5 ps | 319 | 28 | 49 of 486 | 0 of 140 | 3.5e-3 |
| bulk DMI | 0.1 ps | 28 | 6.8 | 0 of 282 | 0 of 282 | 2e-7 |
| bulk DMI | 5 ps | 256 | 19 | 43 of 538 | 0 of 288 | 1.3e-3 |
| magnet and electrode | 5 ps | 3.0 | 2.1 | 0 of 615 | 0 of 615 | 2e-7 |

- Interfacial DMI: skyrmion in a disk, `examples/example9.py`, during 20 ps (`max(dt)` = 0.1 ps) or
  100 ps (5 ps).
- Bulk DMI: same disk, with `DMI_bulk` = -3e-3 J/m² instead of the interfacial DMI.
- Magnet and electrode: mesh of `examples/example5.py`, without spin accumulation, during 100 ps.

### Effect on the solution

With the same sequence of time steps, the two preconditioners give the same
$\langle\mathbf{u}\rangle$ within 3e-9 (slab of 48192 nodes) to 2e-7 (bulk DMI). The sequences
differ when the solver fails with the diagonal. In the reversal above (200 ps), the deviation remains
below the effect of the time step control:

| change | max deviation of $\langle\mathbf{u}\rangle$ |
|---|---|
| tolerance 1e-9 instead of 1e-6, with the blocks | 8e-8 |
| diagonal instead of blocks | 3.4e-3 |
| `max(du)` 0.01 instead of 0.02, with the blocks | 1.6e-2 |

This no longer holds in longer simulations with a low damping, see below.

## Choice of `max(dt)` with a low damping

With $\alpha = 0.02$ and `max(dt)` = 5 ps, the slab above (48192 nodes) does not relax to its
equilibrium. The time step, 0.2 to 1 ps during the reversal, increases when the magnetization slows
down, and reaches 3 to 4 ps between 1 and 2 ns. Short-wavelength precession then appears, with local
deviations of about 1°, and persists until the end of the simulation (5 ns). Afterwards, the limit
on `max(du)` keeps the time step around 1 ps (90th percentile: 1.4 ps).

This is visible on the energy, but hardly on the average magnetization. Deviations from the
diagonal preconditioner, with the same `max(dt)`:

| quantity | field (-24.6, 4.3, 0) mT | field (-35.5, -6.3, 0) mT |
|---|---|---|
| exchange energy, mean from 3 to 5 ns | +44 % | +52 % |
| total energy, mean from 4 to 5 ns | +0.56 % | +0.29 % |
| $\langle\mathbf{u}\rangle$, maximum over 5 ns | 3.8e-3 | 7.5e-3 |

The average magnetization is therefore not sufficient to detect the problem: the total energy has to
be checked. It should decrease to a constant value when the applied field is constant.

`max(dt)` = 1 ps is the recommended value. Simulations with the blocks, from the same state at 1.4 ns,
under the first field:

| `max(dt)` | $E_{tot}$ at 3 ns, difference with the diagonal at 5 ps | short waves at 2.9 ns | behaviour of the short waves |
|---|---|---|---|
| 5 ps | +1.6e-20 J | 5e-3 | large, sustained |
| 3 ps | +1.3e-20 J | 4e-3 | large, sustained |
| 2 ps | +8e-23 J | 1e-5 | slowly growing |
| 1.5 ps | +4e-23 J | 9e-7 | damped |
| 1 ps | -7e-24 J | 8e-7 | damped |

The short waves are measured by the rms value of $u_z$ in the middle plane, for the wavelengths
between 6 and 17 nm. The total energy is -3.08e-18 J. At 2 ps the energy decreases normally up to
3 ns, but the short waves double between 2 and 2.9 ns: this value is not safe. Simulated over 5 ns
from the start, the scheme becomes unstable after about 3 ns: the total energy rises again from
3.2 ns, and it is 0.4 % too high at 5 ns. The simulation at 1.5 ps lasted only up to 3 ns. When
`max(dt)` is reduced to 1 ps at 3.08 ns, the excess of energy is divided by more than 100 in
0.12 ns.

### Origin

More than 90 % of the spectral power of the deviation is in spin waves of 10 to 15 nm wavelength,
uniform through the thickness. Their period is 3 to 6 ps, twice the time step: they are a numerical
mode, not physical spin waves (see below).

The cause is the time step, not the preconditioner:

- With the blocks and `max(dt)` = 5 ps, a tolerance of 1e-9 does not change the result.
- The diagonal does not relax either when it is allowed to make larger time steps. With `max(iter)` =
  20000 instead of 700, `max(dt)` = 5 ps, and the same initial state, the excess of total energy
  decreases to 3.4e-22 J at 2.6 ns, then increases to 2.6e-21 J at 3 ns. The effect is weaker than with
  the blocks, as the solver still fails in 140 solves out of 1539: the time step exceeds 2 ps during
  only 18 % of the simulated time.

With the diagonal and the default `max(iter)`, the failures of the solver, at about 1.2 ps, limit the
time step and hide the effect. With the blocks the solver no longer fails, and `max(dt)` has to be set.

The time step is limited by the demagnetizing field. The exchange is implicit. The demagnetizing
field enters the right-hand side as

```math
\mathbf{H}_d(\mathbf{u}^n) + \theta\,\delta t\,\mathbf{H}_d(\mathbf{v}^{n-1})
```

The first term uses the magnetization at the start of the step, and is exact. The second one, of
order $\delta t$, uses the velocity of the previous step instead of the unknown $\mathbf{v}^n$: it
is explicit. Both are computed by `Fem::compute_all` at the end of the previous step.

- Without the surface charges (`suppress_charges`), which produce most of the demagnetizing field of a
  thin slab, the short waves do not grow, even with time steps of 5 ps. This changes the physical
  problem: it is only a test of the scheme.
- A linear stability analysis of the scheme, for plane waves in a uniformly magnetized film, gives
  growing short waves with the explicit demagnetizing field, and none with an implicit one. It is
  approximate: it places the threshold between 1 and 1.5 ps, below the one of the simulations.

The lag of the second term was measured at each time step, without any additional FMM: after a step,
the magnetostatics gives $\mathbf{H}_d(\mathbf{v}^n)$, while the step has used
$\mathbf{H}_d(\mathbf{v}^{n-1})$. The ratio of the rms values over the volume, under the first
field, from the start (median over each interval):

```math
\frac{\lVert\mathbf{H}_d(\mathbf{v}^n)-\mathbf{H}_d(\mathbf{v}^{n-1})\rVert}{\lVert\mathbf{H}_d(\mathbf{v}^n)\rVert}
```

| `max(dt)` | 1 to 2 ns | 2 to 3 ns | 3 to 4 ns | 4 to 5 ns |
|---|---|---|---|---|
| 1 ps | 0.07 | 0.05 | 0.05 | 0.05 |
| 2 ps | 0.10 | 0.19 | 1.38 | 1.36 |
| 5 ps | 0.36 | 1.26 | 1.28 | 1.30 |

When the scheme is stable, the lag is small and constant, and increases with the time step. When the
short waves grow, it exceeds 1 and approaches 2: $\mathbf{v}^n \approx -\mathbf{v}^{n-1}$, the
velocity changes sign at each time step. The lagged term then acts in the direction opposite to the
exact one, and sustains the oscillation. Only the stabilization of the exchange damps it.

The same analysis suggests why the short waves persist when the time step is back to about 1 ps. The
prefactor of the implicit exchange (`timing::set_dt`) brings a damping that depends on the ratio of
the time step to `max(dt)`. A time step of 1 ps is stable with `max(dt)` = 1 ps, but not with
`max(dt)` = 5 ps.

### Number of layers

The slab above has two layers of elements in its thickness. With four layers,
`Cuboid([-250, -62.5, -1.5], [250, 62.5, 1.5], 250, 63, 4)` (80320 nodes), the behaviour is the same.
Excess of total energy at 3 ns over `max(dt)` = 1 ps, with the same number of layers:

| field (mT) | `max(dt)` | 2 layers | 4 layers |
|---|---|---|---|
| (-24.6, 4.3, 0) | 5 ps | +0.47 % | +0.44 % |
| (-35.5, -6.3, 0) | 5 ps | +0.29 % | +0.33 % |

At 2 ps, under the first field, the short waves also grow with four layers, from 6e-6 at 2 ns to 4e-5 at
2.9 ns.

The number of layers changes the solution itself. With `max(dt)` = 1 ps, between two and four layers,
the total energy at 3 ns changes by 0.4 % (first field), and the first zero of
$\langle u_x\rangle$ goes from 137.89 to 138.74 ps (first field) and from 136.52 to 137.43 ps (second
field).

### Comparison with `max(dt)` = 1 ps

With `max(dt)` = 1 ps, the two preconditioners agree up to 5 ns, under both fields of the standard
problem: the total energies at 5 ns are equal within 2e-9 (relative), and the deviation between the
preconditioners does not exceed the one between two runs with the diagonal. The blocks remain faster
(24 cores of an AMD EPYC 9654 per simulation, mean of two runs, 5 ns):

| field (mT) | iterations, diagonal | blocks | failures, diagonal | blocks | total time, diagonal | blocks |
|---|---|---|---|---|---|---|
| (-24.6, 4.3, 0) | 271 | 23 | 65 | 0 | 5337 s | 2249 s |
| (-35.5, -6.3, 0) | 192 | 19 | 105 | 0 | 5674 s | 2846 s |

The relaxation with $\alpha = 1$ is not affected: with `max(dt)` = 5 ps, the states at 2 ns differ by
less than 0.002°.

The value of 1 ps holds for this slab and this material. In another case, check that the results no
longer change when `max(dt)` is divided by two.
