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
differ when the solver fails with the diagonal: the deviation, up to a few 1e-3, remains below the effect of the time step control. In
the reversal above:

| change | max deviation of $\langle\mathbf{u}\rangle$ |
|---|---|
| tolerance 1e-9 instead of 1e-6, with the blocks | 8e-8 |
| diagonal instead of blocks | 3.4e-3 |
| `max(du)` 0.01 instead of 0.02, with the blocks | 1.6e-2 |
