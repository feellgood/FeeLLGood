# scalFMMlight: implementation, speed and numerical isotropy

## Context

The demagnetizing field is computed in `src/fmm_demag.h` with the fast multipole method (FMM) of
scalFMMlight, a small library embedded in `src/scalFMMlight/`. It is derived from
[ScalFMM](https://gitlab.inria.fr/solverstack/ScalFMM) 1.5.2 (commit 22b9e4f6cf4), reduced to the
needs of feeLLGood: 9 header files, that compute a scalar potential only, with the rotation kernel,
in double precision, for separate sources and targets, with OpenMP threads.

This note describes how the potential is computed, the time it takes, and the errors related to
the orientation of the sample. The choice of the height of the octree, the number of particles and
the meshes E1 to E3 are described in [octree_height.md](octree_height.md).

| File (in `src/scalFMMlight/`)                   | Content                                         |
|-------------------------------------------------|-------------------------------------------------|
| `Containers/FOctree.hpp`, `FSubOctree.hpp`      | octree                                          |
| `Components/FTypedLeaf.hpp`, `FParticleType.hpp`| leaf, with its sources and its targets          |
| `Core/FFmmAlgorithmThreadTsm.hpp`               | sequence of the FMM steps, OpenMP loops         |
| `Kernels/Rotation/FRotationCell.hpp`            | multipole and local expansions of a cell        |
| `Kernels/Rotation/FRotationKernel.hpp`          | P2M, M2M, M2L, L2L, L2P                         |
| `Kernels/P2P/FP2PParticleContainerIndexed.hpp`  | positions, and charges or potentials of a leaf  |
| `Kernels/P2P/FP2PR.hpp`                         | P2P, near-field interactions                    |

## Computation of the potential

`fmm::calc_demag` computes the potential of $\mathbf{u}$ (`phi`) and, with the default
`FIRST_ORDER=OFF`, that of $\mathbf{v}$ (`phiv`), in a single pass of the FMM:

1. for each potential, the charges of the Gauss points are computed from $\mathbf{u}$ or
   $\mathbf{v}$ (`fmm::calc_charges`), together with the corrections of the triangles for their own
   nodes (`Tri::correctionCharges`);
2. the charges are copied to the leaves, the potentials and the expansions are set to zero;
3. the FMM algorithm is executed;
4. the potentials are read from the leaves, and stored in the nodes.

Steps 2 to 4 are done by `fmm::demag`.

### Two potentials in one pass

The two potentials are sums over the same particles, with different charges. The number of
potentials, `NVALS`, is 2, or 1 with `FIRST_ORDER=ON`. It is a template parameter of the cells and
of the particle containers, from which the kernel and P2P read it:

- a leaf stores its positions once, and `NVALS` arrays of charges or potentials;
- a coefficient $(l,m)$ of an expansion (`FRotationCell::Coef`) contains the real and imaginary
  parts for each potential: (re, im, re, im).

The pass shares between the potentials the traversal of the tree, the distances of P2P and the solid
harmonics of P2M and L2P.

### Parallel loops

Steps 1, 2 and 4 are parallel OpenMP loops over the elements, or over the lists `fmm::leaves` and
`fmm::cells`, which are built once by the constructor. Only the sum of the corrections is
sequential, because a node belongs to several triangles: `Tri::correctionCharges` returns the
contributions of a triangle to its three nodes, they are stored in `fmm::triCorr`, then added to
`fmm::corr`. These loops matter on a many-core machine: if they are sequential, they take more than
half of the time with 96 threads (see below).

### Near field (P2P)

The inner loop of `FullRemote`, over the sources of a leaf, is vectorized by the compiler, with
`#pragma omp simd reduction(+:tpo0,tpo1)`, one sum for each potential: the inverse of the distance
is computed once, and multiplied by the two charges. The coordinates are read through a raw pointer:
with GCC 15, no speedup was measured when they are read through the Eigen accessors `x()`, `y()` and
`z()`.

### Expansions (P2M and L2P)

P2M and L2P need the regular solid harmonics of each particle. With $(a, \theta, \phi)$ the
spherical coordinates, and $(x, y, z)$ the cartesian coordinates, of the particle relative to the
center of its leaf, they are

```math
R_{l,m} = \frac{a^l}{(l+m)!} P_{l,m}(\cos\theta) e^{i m (\phi + \pi/2)},
\qquad 0 \le m \le l \le P
```

with $P = 9$. They are homogeneous polynomials of $x$, $y$ and $z$, that `solidHarmonics` computes
by recurrence, starting from $R_{0,0} = 1$:

```math
\begin{aligned}
R_{m,m} &= \frac{y - i x}{2m} R_{m-1,m-1} \\
R_{m+1,m} &= z R_{m,m} \\
R_{l,m} &= \frac{(2l-1) z R_{l-1,m} - a^2 R_{l-2,m}}{(l-m)(l+m)}, \qquad l \ge m+2
\end{aligned}
```

There is no trigonometric function, no square root, and no singularity at the center of the leaf
or on its $z$ axis. The particles are processed in blocks of `W = 8`, so that the loops over a
block are vectorized. The last block of a leaf is completed with zero charges.

`unit-tests/ut_legendre.cpp` compares these harmonics with their definition in spherical
coordinates, using `computeLegendre`, and checks their values at the center of the leaf.

`unit-tests/ut_fmm.cpp` compares the potentials of the whole FMM with direct sums, with independent
random charges for each potential.

### Translations (M2M, M2L and L2L)

A translation is a rotation that aligns the $z$ axis with the direction of the translation, a
translation along $z$, and the inverse rotation. Its coefficients do not depend on the charges, and
are real, or complex of modulus 1 for the rotations around $z$. With two potentials, a `Coef` fills
an AVX register of 4 doubles, hence each operation handles both expansions. `Coef` is a vector type
(attribute `vector_size` of GCC and Clang), defined by a specialization of `FExpansionCoef` for each
value of `NVALS`: GCC 13 does not support this attribute when it depends on a template parameter.

## Speed

### Conditions

Two AMD EPYC 9654 processors (2 x 96 cores, AVX-512), GCC 15.2, TBB, no MKL. The meshes are
ellipsoids generated by the class `Ellipsoid` of `python-modules/meshMaker.py`. E2 and E3 are
described in [octree_height.md](octree_height.md), E4 is the same ellipsoid as E3 with a finer mesh:

| mesh | `r1` | `r2` | `mesh_size` | nodes  | tetrahedrons | triangles | particles | octree height |
|------|------|------|-------------|--------|--------------|-----------|-----------|---------------|
| E2   | 20   | 30   | 2           | 5587   | 28096        | 4168      | 162739    | 4             |
| E3   | 60   | 80   | 3.5         | 22061  | 120211       | 11172     | 667804    | 5             |
| E4   | 60   | 80   | 2           | 107200 | 619382       | 33402     | 3337718   | 6             |

The compared versions are:

- **ScalFMM**: ScalFMM 1.5.2, as used by commit 53aa6acc5. Its P2P is written with AVX intrinsics;
- **scalar**: scalFMMlight at commit 5b4f3cda5, with a scalar P2P loop;
- **P2P**: commit ae73b3f31 ("scalFMMlight: vectorize the P2P inner loop");
- **P2P + loops + P2M/L2P**: commit f942a0978 ("scalFMMlight: vectorize P2M and L2P"), which also
  includes commit d8408e99a ("Compute the FMM charges and potentials in parallel");
- **one pass**: commit fe1413dd7 ("Compute the potentials of u and v in one FMM pass").

The versions before "one pass" compute the two potentials by two passes of the FMM.

### Results

Magnetostatics per step (potentials of $\mathbf{u}$ and $\mathbf{v}$), as printed in verbose mode,
in ms. Each value is the median over the steps, then over three runs:

| mesh | threads | ScalFMM | scalar | P2P  | P2P + loops + P2M/L2P | one pass | one pass relative to ScalFMM |
|------|---------|---------|--------|------|-----------------------|----------|------------------------------|
| E2   | 8       | 51.5    | 127    | 53.0 | 38.8                  | **20.8** | -60 %                        |
| E3   | 8       | 184     | 353    | 191  | 131                   | **63.9** | -65 %                        |
| E4   | 8       | 969     | 1592   | 1023 | 718                   | **342**  | -65 %                        |
| E2   | 96      | 14.6    | 27.5   | 16.1 | 12.4                  | **8.9**  | -39 %                        |
| E3   | 96      | 53.7    | 65.2   | 53.4 | 25.1                  | **16.4** | -69 %                        |
| E4   | 96      | 253     | 295    | 259  | 97                    | **52.8** | -79 %                        |

On E2 with 96 threads, the median of a run varies a lot: from 8.1 to 12.6 ms with one pass.

With one pass, the whole time step is 36 to 44 % shorter than with ScalFMM with 8 threads, and 20 to
22 % shorter on E3 and E4 with 96 threads. On E2 with 96 threads, it is not shorter (56 ms instead
of 54 ms): this mesh is too small to benefit from so many threads.

Time of each phase for one potential on E4, in ms, measured with temporary timers in a single run.
"Loops" are the steps 1, 2 and 4 above:

| phase | ScalFMM, 8 threads | scalar, 8 threads | P2P, 8 threads | all, 8 threads | P2P, 96 threads | all, 96 threads |
|-------|--------------------|-------------------|----------------|----------------|-----------------|-----------------|
| loops | not measured       | not measured      | 77.6           | 23.1           | 79.6            | 7.5             |
| P2M   | 108.8              | 108.0             | 107.6          | 19.8           | 9.7             | 2.0             |
| M2M   | 1.6                | 1.8               | 1.8            | 1.8            | 0.5             | 0.5             |
| M2L   | 176.1              | 192.7             | 192.5          | 192.9          | 22.7            | 23.7            |
| L2L   | 1.8                | 1.9               | 1.9            | 1.9            | 0.8             | 0.8             |
| L2P   | 7.9                | 9.8               | 9.9            | 2.2            | 1.7             | 1.2             |
| P2P   | 113.0              | 403.2             | 120.7          | 117.4          | 15.6            | 13.2            |

With one pass, the phases compute both potentials. They are compared with twice the times of the
columns "all":

| phase | two passes, 8 threads | one pass, 8 threads | two passes, 96 threads | one pass, 96 threads |
|-------|-----------------------|---------------------|------------------------|----------------------|
| loops | 46.2                  | 41.0                | 15.0                   | 8.3                  |
| P2M   | 39.6                  | 23.9                | 4.0                    | 2.2                  |
| M2M   | 3.6                   | 1.7                 | 1.0                    | 0.6                  |
| M2L   | 385.8                 | 151.6               | 47.4                   | 22.6                 |
| L2L   | 3.8                   | 2.3                 | 1.6                    | 1.3                  |
| L2P   | 4.4                   | 2.5                 | 2.4                    | 1.2                  |
| P2P   | 234.8                 | 118.7               | 26.4                   | 15.1                 |

For one pass, "loops" is the difference between the magnetostatics and the FMM. P2P takes the same
time for two potentials as for one. The gain is larger on M2L, whose operations are vectorized only
when the two expansions are handled together. M2L and P2P still take most of the time.

Accuracy: the final energies of all these versions agree within $10^{-12}$, and
`ci-tests/full_test.py` gives a relative error of $6.5 \times 10^{-7}$ on the energy (threshold
$10^{-5}$). The potentials computed by one pass and by two passes agree within $7 \times 10^{-16}$
of their maximum.

### Laptop with AVX2

Same meshes, magnetostatics per step in ms, on a laptop with an Intel Core i7-12700H (6 performance
cores and 8 efficient cores, AVX2 without AVX-512), GCC 13.3, TBB, no MKL. With 6 threads, the
process is bound to the performance cores, one thread per core; with 20 threads, it uses the whole
processor:

| mesh | threads | ScalFMM | P2P + loops + P2M/L2P | one pass | one pass relative to ScalFMM |
|------|---------|---------|-----------------------|----------|------------------------------|
| E2   | 6       | 96.5    | 79.6                  | **41.2** | -57 %                        |
| E3   | 6       | 338     | 265                   | **126**  | -63 %                        |
| E4   | 6       | 1850    | 1471                  | **698**  | -62 %                        |
| E2   | 20      | 82.1    | 68.8                  | **35.9** | -56 %                        |
| E3   | 20      | 267     | 213 to 429            | **104**  | -61 %                        |
| E4   | 20      | 1500    | 1222                  | **624**  | -58 %                        |

As above, each value is the median over the steps, then over three runs. The order of the versions
was changed between the runs, because the processor reaches 90 to 99 °C and reduces its frequency:
the absolute times depend on the cooling. The three runs of one case were too scattered for a median
to be meaningful: their range is given.

As with AVX-512, one pass takes about half the time of two passes. The whole time step is 41 to 54 %
shorter than with ScalFMM, and the final energies agree within $10^{-12}$.

### Truncation of the expansions

Relative error in norm 2 over the nodes of E4, compared with the direct sum, and time of the
magnetostatics, for one pass and different values of $P$ (`scal_fmm::P`). The fields $\mathbf{u}$
and $\mathbf{v}$ are smooth functions of the position, varying over the size of the sample, and the
magnetostatics is computed alone, 30 times in a row (median):

| $P$   | error (u) | error (v) | 8 threads | 96 threads |
|-------|-----------|-----------|-----------|------------|
| **9** | 2.5e-5    | 4.6e-5    | 342 ms    | 67 ms      |
| 11    | 8.6e-6    | 1.3e-5    | 432 ms    | 84 ms      |
| 13    | 3.2e-6    | 5.3e-6    | 551 ms    | 140 ms     |

These times were measured with a prototype of "one pass", which computes the same operations.
With $P \ge 11$, the precomputed coefficients of the kernel exceed the default size of the stack
(8 MB), where the object `fmm` of `main` is created: feeLLGood would crash. $P$ cannot be increased
without allocating them on the heap.

## Numerical isotropy

The potential of a magnetized body does not depend on the orientation of the axes, but the cells
of the octree are cubes aligned with $x$, $y$ and $z$. This section quantifies the resulting
artificial anisotropy, and checks that the cartesian recurrence of P2M and L2P does not
contribute to it.

### Method

The sample is a cube of 50 nm with $M_s = 8 \times 10^5$ A/m, generated with gmsh 4.14.0 by

```python
from feellgood.meshMaker import Hexahedron

Hexahedron(50, 50, 50, mesh_size, "surf", "vol").make("cube.msh")
```

| `mesh_size` (nm) | nodes | tetrahedrons | triangles | particles |
|------------------|-------|--------------|-----------|-----------|
| 2.5              | 7332  | 36598        | 5652      | 205598    |
| 1.5              | 32680 | 178405       | 16394     | 957601    |

Two magnetization states are used:

- uniform, along $z$;
- a vortex of axis $z$ centered at $(x, y) = (5, 3)$ nm, off the axes of symmetry of the cube:
  $m_z = \exp(-r^2 / r_c^2)$ with $r_c = 8$ nm and $r$ the distance to the axis, the other
  component being orthoradial.

A rotation $\mathcal{R}$ is applied to both the nodes and the magnetization. The potential of each
node is compared with its value without rotation, and the field of each tetrahedron,
$\mathbf{H} = -\nabla \phi$ with the gradient of the finite elements, is compared with
$\mathcal{R} \mathbf{H}$. The rotations are:

- 20 random rotations, drawn uniformly (normalized quaternions with normally distributed
  components). The edges of the rotated cube are 13° to 51° away from the closest axis;
- one rotation of 45° around $z$;
- as a control, four rotations that exchange the axes: 90° around $x$, $y$ and $z$, and 120°
  around $[111]$. They transform the octree into itself.

The direct sum over all the sources, without FMM, is the reference. Three versions of the FMM are
compared. They differ by the library, and by the computation of the solid harmonics in P2M and L2P:

| version         | library       | solid harmonics of P2M and L2P               | commit    |
|-----------------|---------------|----------------------------------------------|-----------|
| ScalFMM         | ScalFMM 1.5.2 | spherical coordinates (`atan2`, `sin`, `cos`)| 53aa6acc5 |
| light-spherical | scalFMMlight  | spherical coordinates, as in ScalFMM         | d8408e99a |
| light-cartesian | scalFMMlight  | recurrence on the cartesian coordinates      | f942a0978 |

The computation of the harmonics is the only difference between light-spherical and
light-cartesian: comparing them isolates the effect of the cartesian recurrence. These versions
compute one potential per pass. The study also applies to commit fe1413dd7 (one pass for two
potentials), which gives the same potentials to within rounding errors.

Below, the rms deviations are relative to the rms value of $\phi$ or $|\mathbf{H}|$, and the
maximal deviations are relative to the maximum of $|\phi|$ or $|\mathbf{H}|$.

### Effect of the cartesian recurrence

For all the states, meshes and random rotations, light-cartesian and ScalFMM both agree with
light-spherical to within rounding errors: the maximal deviation is $7 \times 10^{-16}$ on $\phi$
and $3 \times 10^{-14}$ on $\mathbf{H}$. The cartesian recurrence introduces no anisotropy: it
evaluates the same polynomials in a different way. Moreover, the set of the harmonics of degree
$l \le P$ is invariant under rotation.

### Effect of the octree

Deviation between the rotated and the non-rotated cube, for the 20 random rotations: mean of the
rms deviations, and largest of the maximal deviations. ScalFMM, light-spherical and light-cartesian
give the same values:

| state   | nodes | $\phi$, rms | $\phi$, max | $\mathbf{H}$, rms | $\mathbf{H}$, max |
|---------|-------|-------------|-------------|-------------------|-------------------|
| uniform | 7332  | 3.3e-5      | 2.3e-4      | 3.4e-4            | 2.4e-3            |
| uniform | 32680 | 3.4e-5      | 2.3e-4      | 4.5e-4            | 4.5e-3            |
| vortex  | 7332  | 7.4e-5      | 3.4e-4      | 4.4e-4            | 2.6e-3            |
| vortex  | 32680 | 7.5e-5      | 4.3e-4      | 6.2e-4            | 4.5e-3            |

- The direct sum is invariant under rotation: the maximal deviation on $\mathbf{H}$ is
  $2 \times 10^{-13}$. The deviations above come from the FMM: the orientation changes the
  distribution of the interactions between near field and far field, and thus the truncation
  error of the expansions.
- The control rotations confirm it: the deviation is about $10^{-15}$ on $\phi$. There is one
  exception, the rotation of 90° around $x$ with 32680 nodes: a single node, located on a median
  plane of the cube, which is a boundary between leaves, moves to the other side of this boundary
  because of its rounding error. Its potential changes by $4 \times 10^{-5}$.
- The error on $\phi$ does not depend on the mesh size, hence the error on its gradient increases
  when the mesh is refined.
- In this example, the rms deviation on $\mu_0 \mathbf{H}$ is 0.1 to 0.2 mT, and the largest one,
  in a single tetrahedron, about 4 mT.

For comparison, the discretization error of the uniform state, i.e. the deviation of the direct sum
from the analytical solution of the cube, is:

| nodes | $\phi$, rms | $\mathbf{H}$, rms |
|-------|-------------|-------------------|
| 7332  | 3.1e-5      | 7.9e-2            |
| 32680 | 1.5e-5      | 5.0e-2            |

On $\phi$, it is comparable to the effect of the octree. On $\mathbf{H}$, evaluated at the center
of the tetrahedrons, it is 100 to 200 times larger, mostly because of the divergence of the field at
the edges of the cube.

### Effect on the energy

The demagnetizing energy, computed as $-\frac{\mu_0}{2} \int \mathbf{M} \cdot \mathbf{H} dV$,
depends on the orientation by less than 1 J/m^3 over all the rotations: 0.9 J/m^3 for the uniform
state, and 0.7 J/m^3 for the vortex, with 32680 nodes. This is respectively 7e-6 and 3e-5 of the
demagnetizing energy, or 0.03 and 0.02 $k_B T$ at 300 K for this cube. It is negligible in most
cases, but could matter when the physical effects are of the order of 1 J/m^3, such as a very weak
pinning.

### Limits

Only one shape was tested, with static magnetization states. The effect on the dynamics was not
evaluated.

## Possible improvements

- Speed up M2L, the longest phase on the large meshes, for instance by handling several
  translations together with the wider AVX-512 registers.
- Check the threshold of 150 particles per leaf, as the relative costs of the phases depend on the
  implementation of the kernel.
- Allocate the kernel on the heap, then use $P = 11$: it is about three times more accurate than
  $P = 9$ for a magnetostatics 25 % longer. The effect on the isotropy remains to be measured.
