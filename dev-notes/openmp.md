# From TBB to OpenMP: the parallel loops outside the FMM

A time step of feeLLGood contains many loops over the nodes, the elements or the rows of a matrix.
These loops are shared between several *threads*, each thread running on one core of the processor.

In `master` (commit 53aa6acc5), two different tools share the work:

- the FMM, which computes the demagnetizing field, uses **OpenMP**;
- all the other loops use the parallel algorithms of the C++17 library, which rely on **TBB**.

On this branch, all the loops use OpenMP. This note explains why, then goes through the loops that
were modified outside the FMM, from the simplest one to the most subtle one. It ends with the way to
run feeLLGood on several cores.

## Why a single tool?

OpenMP and TBB do not know each other: each one creates its own threads. With 32 cores, there are
about 32 OpenMP threads and 32 TBB threads, for 32 cores only.

This would be harmless if the threads that have nothing to do were sleeping. But at the end of a
loop, an OpenMP thread stays awake for a short time, in case another loop follows. It then keeps its
core busy while doing nothing useful. A time step alternates between the two tools:

```
FMM (OpenMP)  ->  integrals, matrix, solver (TBB)  ->  FMM (OpenMP)  ->  ...
```

so that, at each change, the threads of one tool are slowed down by those of the other.

The duration of a time step shows it. The two versions compared here have the same FMM, only the
other loops differ:

| nodes  | cores | OpenMP and TBB | OpenMP only |
|--------|-------|----------------|-------------|
| 5587   | 32    | 93 ms          | **36 ms**   |
| 22061  | 32    | 160 ms         | **114 ms**  |
| 107200 | 32    | 657 ms         | **646 ms**  |

The larger the mesh, the smaller the gain: the time lost at each change matters less when the loops
themselves are long. With 8 cores, the gain is only seen on the smallest mesh (46 ms instead of 64
ms), and the largest one is 2 % slower (1105 ms instead of 1087 ms).

## The modified loops

### 1. Independent iterations: the matrix-vector product

This is the simplest case. To compute $Y = K X$, each row of the matrix gives one component of $Y$.
No row needs the result of another one, so they can be computed in any order, by any thread.

Before, in `src/algebra/sparseMat.h`:

```cpp
std::transform(EXEC_POL, rows.begin(), rows.end(), Y.begin(),
    [&X](const SparseVector &row)
    {
    double val = 0;
    for (size_t k = 0; k < row.indices.size(); ++k)
        val += row.values[k] * X[row.indices[k]];
    return val;
    });
```

After:

```cpp
#pragma omp parallel for schedule(static)
for (size_t i = 0; i < rows.size(); ++i)
    {
    const SparseVector &row = rows[i];
    double val = 0;
    for (size_t k = 0; k < row.indices.size(); ++k)
        val += row.values[k] * X[row.indices[k]];
    Y[i] = val;
    }
```

The computation is the same. It is now an ordinary `for` loop, and the line `#pragma omp` asks for
sharing it:

- `parallel for`: distribute the iterations of the next loop among the threads;
- `schedule(static)`: cut the loop into equal parts, one for each thread. With 1000 rows and 4
  threads, the first thread computes the rows 0 to 249, the second one the rows 250 to 499, etc.

The variables declared inside the loop, such as `val`, are private: each thread has its own.

The functions `setBasis()` and `evolution()` of `src/mesh.h`, which update each node independently
of the others, are modified in the same way.

### 2. Equal shares of work: the integrals over the tetrahedrons

`LinAlgebra::prepareElements()` computes the integrals of each tetrahedron. They are independent
too, but only the magnetic tetrahedrons have something to compute.

Before, in `src/linear_algebra.cpp`, the loop visited all the tetrahedrons and skipped some of them:

```cpp
std::for_each(EXEC_POL, msh->tet.begin(), msh->tet.end(),
              [this, &calc_Hext, &t_prm](Tetra::Tet &tet)
              {
              if (msh->isMagnetic(tet))
                  { tet.integrales(...); }
              });
```

After, it only visits the magnetic ones, whose list `magTet` is built when the mesh is read:

```cpp
const std::vector<int> &magTet = msh->magTet;
#pragma omp parallel for schedule(static)
for (size_t k = 0; k < magTet.size(); k++)
    {
    Tetra::Tet &tet = msh->tet[magTet[k]];
    tet.integrales(...);
    }
```

Why this change? With `schedule(static)`, each thread receives the same *number* of iterations. If
half of the tetrahedrons were not magnetic, some threads could receive only tetrahedrons to skip.
They would finish at once, and wait for the others. With `magTet`, each thread has the same work.

### 3. A shared result: averages and maximum angle

The average of the magnetization is a sum over the tetrahedrons. This time, all the threads
contribute to the same variable `sum`, and this is dangerous. The instruction `sum += x` is made of
three steps: read `sum`, add `x`, write the result. If two threads read the same value of `sum`, the
one that writes last erases the contribution of the other.

Before, in `mesh::avg()` of `src/mesh.cpp`, the C++ library took care of this:

```cpp
double sum = std::transform_reduce(EXEC_POL, magTet.begin(), magTet.end(), 0.0, std::plus<>(),
    [...](const int &idxElem)
    {
    ...
    return te.weight.dot(val);
    });
```

After, OpenMP does, thanks to the word `reduction`:

```cpp
double sum = 0;
#pragma omp parallel for schedule(static) reduction(+:sum)
for (size_t k = 0; k < magTet.size(); k++)
    {
    ...
    sum += te.weight.dot(val);
    }
```

With `reduction(+:sum)`, each thread adds up its own contributions in a private copy of `sum`, and
the copies are added together at the end of the loop.

**Without `reduction`, the program compiles and runs, but the result can be wrong**, and differ from
one run to the next. This is the main trap of OpenMP.

`mesh::thiele()` is modified in the same way. `mesh::max_angle()` looks for a minimum instead of a
sum, hence `reduction(min:min_dot_product)`.

### 4. Writing in the same place: the assembly of the matrix

In `src/solver.cpp`, each tetrahedron adds its contributions to the matrix. Two neighbouring
tetrahedrons share nodes, so two threads may modify the same coefficient at the same time. A
`reduction` would require one copy of the whole matrix for each thread, which is too much memory.

Another protection is used: each row of the matrix has a lock (`mutex`). In `SparseMatrix::add()`, a
thread takes the lock of the row, adds its contribution, then releases the lock. Another thread that
needs the same row waits for its turn.

This protection already existed, and does not depend on the tool. Only the loop is modified:

```cpp
#pragma omp parallel for schedule(static)
for (size_t k = 0; k < magTet.size(); k++)
    {
    Tetra::Tet &my_elem = msh->tet[magTet[k]];
    buildMat<Tetra::N>(my_elem.ind, my_elem.Kp);   // calls SparseMatrix::add()
    }
```

### 5. A better algorithm instead of threads: the regions of each node

When the initial magnetization depends on the regions, `mesh::init_distrib()` needs the list of the
regions each node belongs to.

Before, *for each node*, it searched all the tetrahedrons in parallel. With 100000 nodes and 600000
tetrahedrons, this is up to 60 billion comparisons.

After, a single loop visits each tetrahedron once, and tells its four nodes which region they belong
to:

```cpp
for (const int tetIdx : volumeRegions[regIdx])
    {
    for (int i = 0; i < Tetra::N; ++i)
        { nodeRegions[tet[tetIdx].ind[i]].insert(regIdx); }
    }
```

This uses a single thread, and yet the program starts faster: 2.1 s instead of 5.6 s with 107200
nodes.

### 6. A step that is no longer parallel: the sort of the edges

When the mesh is read, the list of its edges is sorted. OpenMP has no sort function, so `std::sort`
is now called without `EXEC_POL`, and uses a single thread. The price is small, and is paid only
once per simulation:

| tetrahedrons | sort with TBB | sort with a single thread |
|--------------|---------------|---------------------------|
| 619382       | 0.02 s        | 0.3 s                     |
| 4955056      | 0.14 s        | 2.4 s                     |

### Summary

| file                      | function                   | what the threads share     | solution              |
|---------------------------|----------------------------|----------------------------|-----------------------|
| `src/algebra/sparseMat.h` | `mult()`                   | nothing                    | `parallel for`        |
| `src/mesh.h`              | `setBasis()`, `evolution()`| nothing                    | `parallel for`        |
| `src/linear_algebra.cpp`  | `prepareElements()`        | nothing                    | `parallel for`        |
| `src/mesh.cpp`            | `avg()`, `thiele()`        | a sum                      | `reduction(+:...)`    |
| `src/mesh.h`              | `max_angle()`              | a minimum                  | `reduction(min:...)`  |
| `src/solver.cpp`          | `solve()`                  | the rows of the matrix     | one lock per row      |
| `src/mesh.h`              | `init_distrib()`           | not parallel               | better algorithm      |
| `src/mesh.h`              | constructor of `mesh`      | not parallel               | `std::sort`           |

To write a new parallel loop, ask this question first: *do two iterations write in the same
variable?* If they do not, use the first form. If they do, use a `reduction` or a lock. Do not use
`std::execution::par`, which would bring the second set of threads back.

## Consequences for the user

### The number of threads

```yaml
demagnetizing_field_solver:
  nb_threads: 32
```

In `master`, this number only applies to the FMM: TBB ignores it and uses all the available cores.
It now applies to the whole program, despite the name of the section. **A small value that had
little effect before can thus make the simulation slower**: it has to be increased.

With 0, the default, feeLLGood uses all the processors it is allowed to use. In `master`, it counts
all those of the machine, even if `taskset` allows only some of them.

To use a single thread, for debugging, compile with `cmake . -DENABLE_SEQ=ON`.

### Several simulations at the same time

Give each simulation its own cores with `taskset`, and *bind* the threads, i.e. forbid them to move
from one core to another:

```
export OMP_PROC_BIND=true OMP_PLACES=cores
taskset -c 0-31  feellgood first.yml &
taskset -c 32-63 feellgood second.yml &
```

with `nb_threads: 32` in both files. Never bind the threads without `taskset`: all the simulations
would then use the same cores.

Why bind them? A shared loop ends when its slowest thread has finished. The operating system may
move the threads, and sometimes puts two of them on the same core. They must then take turns, and
all the others wait. This is the most likely explanation of the delays measured with 96 threads on
96 cores, but we only checked that they disappear when the threads are bound:

| nodes  | time step, not bound | time step, bound |
|--------|----------------------|------------------|
| 5587   | 61 ms                | **45 ms**        |
| 22061  | 124 ms               | **107 ms**       |
| 107200 | 637 ms               | **583 ms**       |

## Conditions of the measurements

- Machine: two AMD EPYC 9654 processors (2 x 96 cores), GCC 15.2, no MKL.
- Cores chosen with `taskset`, and `nb_threads` equal to the number of cores.
- "OpenMP and TBB" is commit 863e4d52d, "OpenMP only" is commit 84e6f8953.
- Meshes: ellipsoids generated by the class `Ellipsoid` of `python-modules/meshMaker.py`, with
  (`r1`, `r2`, `mesh_size`) = (20, 30, 2), (60, 80, 3.5) and (60, 80, 2). The mesh of 4955056
  tetrahedrons is the last one, refined by `gmsh -refine`.
- Time steps: medians over 5 runs, or 3 runs when the threads are bound. The time to start with
  regions was measured once.
