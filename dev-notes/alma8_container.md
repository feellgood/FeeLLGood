# feeLLGood container for AlmaLinux 8

`containers/Containerfile.alma8` builds a [podman][] image containing feeLLGood, its libraries, its
Python module and its command line tools, on top of AlmaLinux 8. It is meant for machines running
AlmaLinux 8 (or a compatible system: RHEL 8, Rocky Linux 8), whose compiler and libraries are too
old to build feeLLGood directly.

[podman]: https://podman.io/

## 1. Podman in a few words

Podman runs programs in *containers*. Its commands are nearly the same as those of Docker.

- An **image** is a read-only set of files: here a minimal AlmaLinux 8 system, plus feeLLGood and
  everything it needs. It is built once from a recipe, the file `containers/Containerfile.alma8`.
- A **container** is a running instance of an image. The programs in it use the kernel and the
  processors of the machine (the *host*), without emulation, but see the files of the image instead
  of those of the host.

**The container has its own file system.** In particular, `/opt/feellgood`, where feeLLGood is
installed, is a directory *of the container*: nothing is written to the `/opt` of the host, and
feeLLGood is not visible there. The only directory shared between the two is the one given by the
option `-v` of `podman run`, which appears in the container as `/workspace` (see section 4).

**Podman is used here in "rootless" mode**, i.e. as an ordinary user: all the commands below are
typed without `sudo`. Administrator rights are only needed to install podman and, if necessary, to
set up the user IDs described in section 2. In this mode:

- The images belong to the user who built or loaded them, and are stored in the home directory, in
  `~/.local/share/containers`. They are not visible to the other users, nor to `sudo podman`.
- The user `root` of the container is the ordinary user on the host: it has no additional rights
  there, and the files it writes in `/workspace` belong to that user.

The most useful commands are:

| Command | Action |
|---|---|
| `podman build` | build an image from a recipe |
| `podman images` | list the images of the user |
| `podman run` | start a program in a new container |
| `podman ps` | list the running containers |
| `podman save`, `podman load` | export an image to a file, import it |
| `podman rmi` | delete an image |

## 2. Requirements

- An x86-64 processor with SSE4.2 and POPCNT (Intel Nehalem, AMD Bulldozer, or later). AVX is not
  needed. To check, on the machine that runs the simulations:
  ```
  grep -o -w -E 'sse4_2|popcnt|avx|avx2|fma' /proc/cpuinfo | sort | uniq -c
  ```
  Each line gives the number of logical processors that have the instruction set. `sse4_2` and
  `popcnt` must be present: the default image then works. If `avx2` and `fma` are present too (Intel
  Haswell, AMD Excavator, or later), an image built for `x86-64-v3` can also be used (see "Build
  options"). On a cluster, check every type of node.
- On the machine that builds the image: Internet access, and about 10 GB of free disk space in the
  home directory. The final image takes 1.2 GB.
- Podman, on the machine that builds the image and on the one that runs it:
  ```
  sudo dnf install podman    # AlmaLinux, RHEL, Rocky Linux, Fedora
  sudo apt install podman    # Debian, Ubuntu
  ```

The rootless mode requires a range of subordinate user IDs, on both machines: the following command
must print a line for each of the two files.
```
grep "^$USER:" /etc/subuid /etc/subgid
```
If it does not (this can happen with accounts managed by LDAP), the administrator can add the
ranges, after having checked that they do not overlap the ones already present in these files:
```
sudo usermod --add-subuids 100000-165535 --add-subgids 100000-165535 USERNAME
podman system migrate    # to be run by the user
```

## 3. Installation

The image can be built on the AlmaLinux 8 machine that runs the simulations (the *target*), or on
another one. The system of the machine that builds the image does not matter, since the compilation
takes place inside an AlmaLinux 8 container: any x86-64 Linux with podman is suitable, for instance
Ubuntu, including under WSL. The resulting image is the same.

| | Case A: build on the target | Case B: build on another machine |
|---|---|---|
| When | the target has Internet access and enough disk space | the target has no Internet access, or little disk space, or there are several targets |
| How to provide the image | nothing to do: `podman build` stores it, ready to use | export it to a file, copy the file, load it on the target |
| `FEELLGOOD_MARCH` (see "Build options") | any value supported by the processor, including `native` | a value supported by the processor of the *target*, never `native` |

### Building the image (cases A and B)

From the root of the repository:
```
podman build -t feellgood:alma8 -f containers/Containerfile.alma8
```
This takes about 15 min on 8 cores, most of it for compiling GMSH. Podman stores the image itself:
no file appears in the current directory, but `podman images` lists `localhost/feellgood`.
Check the result with
```
podman run --rm feellgood:alma8 feellgood --version
```
which must report `ENABLE_SEQ=OFF`, i.e. a parallel executable. In case A, the installation is
finished.

`Containerfile.alma8` is self-sufficient: the rest of the repository is not needed. On a machine
without the repository, download this file alone, and build from the directory that contains it:
```
curl -LO https://raw.githubusercontent.com/feellgood/FeeLLGood/master/containers/Containerfile.alma8
podman build -t feellgood:alma8 -f Containerfile.alma8
```
The source code of feeLLGood is **downloaded from GitHub** during the build: local changes of the
repository are not included in the image.

### Providing the image to the target (case B)

On the machine that built the image, export it to a file and copy it to the target:
```
podman save feellgood:alma8 | gzip > feellgood-alma8.tar.gz    # about 340 MB
scp feellgood-alma8.tar.gz USERNAME@HOST:
```
Without a network connection between the two machines, use for instance a USB drive. Then, on the
target, load the image:
```
gunzip -c feellgood-alma8.tar.gz | podman load
podman run --rm feellgood:alma8 feellgood --version
```
The target needs neither Internet access, nor the repository, nor `Containerfile.alma8`. The file
`feellgood-alma8.tar.gz` can be deleted once loaded. As the images belong to a single user, each
user of the target has to load the file into their own account.

### Build options

Options are given as `--build-arg NAME=value`:

| Name | Default | Meaning |
|---|---|---|
| `FEELLGOOD_REF` | `master` | branch, tag or commit of feeLLGood to build |
| `FEELLGOOD_MARCH` | `x86-64-v2` | target processor of feeLLGood and ScalFMM (option `-march` of GCC 12) |

- `FEELLGOOD_REF` must be more recent than version 0.10.4, whose build system is different.
- `FEELLGOOD_MARCH=x86-64-v2` runs on processors without AVX. `x86-64-v3` needs AVX2 and FMA. The
  choice also sets the vector instructions of ScalFMM, whatever the machine that builds the image.
- `FEELLGOOD_MARCH=native` optimizes for the machine that builds the image. The image may then crash
  with "Illegal instruction" on another machine.

### Updating

Podman reuses the result of the previous build as long as the instructions are the same: it does not
notice that the branch `master` has changed on GitHub. To update feeLLGood, give the commit to
build. Only feeLLGood is then compiled again, not the libraries:
```
podman build -t feellgood:alma8 -f containers/Containerfile.alma8 \
    --build-arg FEELLGOOD_REF=$(git ls-remote https://github.com/feellgood/FeeLLGood.git master | cut -f1)
```
In case B, the new image has then to be provided to the target again.

## 4. Usage

### Running a simulation

From the directory that contains the settings file and the mesh:
```
podman run --rm -v "$PWD:/workspace:Z" feellgood:alma8 feellgood settings.json
```
- `-v "$PWD:/workspace:Z"` makes the current directory available in the container as `/workspace`,
  which is the working directory. The output files are written there, and belong to the user.
- `Z` is required when SELinux is active, which is the default on AlmaLinux: without it, the
  container gets "Permission denied". It changes the SELinux label of all the files of the
  directory: **use it on a simulation directory, never on the home directory itself**. If several
  containers use the same directory at the same time, replace it by `z`.
- `--rm` deletes the container at the end of the simulation (not the output files).

Only the mounted directory is visible: the paths in the settings file must be relative to it, and
must not lead out of it.

It is convenient to define a function in `~/.bashrc`:
```bash
fg-run() { podman run --rm -v "$PWD:/workspace:Z" feellgood:alma8 "$@"; }
```
Then, for instance:
```
fg-run feellgood settings.json
fg-run feellgood --print-defaults > defaults.yml
```

### Complete example

The examples of the repository are in the container, in `/opt/feellgood/share/feellgood/examples`.
The following commands simulate the relaxation of a skyrmion (`example9.py`) in a new directory:
```
mkdir skyrmion && cd skyrmion
fg-run python3 /opt/feellgood/share/feellgood/examples/example9.py
fg-run feellgood skyrmion.json
fg-run fg-sol2vtk skyrmion.msh skyrmion_iter0.sol
```
The first command writes the mesh and the settings, the last one converts a magnetization file for
ParaView.

### Python scripts and tools

The image provides Python 3.12 with the modules `feellgood`, `gmsh`, `numpy`, `h5py`, `matplotlib`,
`meshio` and `vtk`:
```
fg-run python3 my_mesh.py
```
The tools `fg-gensol`, `fg-h5extract`, `fg-merge-sol`, `fg-plot`, `fg-sol2hdf5` and `fg-sol2vtk` are
available. There is no display in the container: plots have to be saved to files, and the graphical
tools `fg-3D` and `fg-configurator` do not work.

### Interactive session

```
podman run --rm -it -v "$PWD:/workspace:Z" feellgood:alma8
```
opens a shell in the container, in `/workspace`. The prompt shows `root`: this is the user itself,
without any privilege on the host.

### Number of threads

By default, feeLLGood uses all the processors of the machine: TBB chooses its number of threads
automatically, and the fast multipole computation of the demagnetizing field (OpenMP) follows
`nb_threads`, whose default value 0 means all the processors.

On a shared machine, restrict feeLLGood to a set of processors with `taskset`. TBB adapts its number
of threads to this set; `nb_threads` has to be given the same value in the settings file. For
instance, for 8 processors:
```yaml
demagnetizing_field_solver:
  nb_threads: 8
```
```
fg-run taskset -c 0-7 feellgood settings.json
```
The options `--cpus` and `--cpuset-cpus` of podman need a cgroup controller that may not be available
in rootless mode.

## 5. Contents of the image

The image is built in two stages. The first one compiles the libraries and feeLLGood; the second
one only keeps the result, in the directory `/opt/feellgood` of the container, without the compilers
and the sources.

| Component | Version | Why not the AlmaLinux 8 package |
|---|---|---|
| GCC | 12 (`gcc-toolset-12`), build only | GCC 8.5 lacks the C++17 header `<execution>` |
| Eigen | 3.4.0 | 3.3.4, feeLLGood needs at least 3.4 |
| oneTBB | 2021.13.0 | TBB 2018.2, without `TBBConfig.cmake`: feeLLGood would be built without its parallel mode |
| Duktape | 2.7.0 | 2.2.0 (EPEL), lacks `globalThis`: feeLLGood stops at startup |
| GMSH | 4.8.4, shared library | no package |
| ANN | 1.1.2 | no package |
| ScalFMM | revision 22b9e4f6cf | no package |
| yaml-cpp | 0.6.2 | EPEL package used |
| Python | 3.12 | AlmaLinux package used; the default Python (3.6) is too old for the `feellgood` module |

The build fails if TBB is not found (`CMAKE_REQUIRE_FIND_PACKAGE_TBB`), instead of silently
producing a sequential executable.

## 6. Tests

The image was built and tested in rootless mode with podman 4.9.3, on an x86-64 machine running
Ubuntu 24.04 without SELinux. The container itself is AlmaLinux 8.10.

- `ci-tests/full_test.py`, run in the container with the installed executable, passes: error of
  9.8e-7 on the magnetization, relative error of 6.5e-7 on the total energy (threshold 1e-5).
- The first 5 ps of `examples/example9.py` agree with an executable compiled on the host with GCC 13
  and `-march=native`, to a relative difference below 1e-9 on every energy term. On an Intel Core
  i7-8650U, which has AVX2, the computing time is the same for `x86-64-v2` and `x86-64-v3` to within
  the fluctuations of the measurement (0.13 to 0.15 s per time step).
- On an Intel Nehalem processor, without AVX, emulated by QEMU (`qemu-x86_64 -cpu Nehalem`):
  `ci-tests/full_test.py` passes with the default image, and the Python modules can be imported. An
  image built for `x86-64-v3` stops there with "Illegal instruction".
- The image exported with `podman save` was loaded into an empty podman storage on the same machine.
  Without network access, it generates the mesh of `example9.py` and runs the simulation.

The unit tests are not run in the image. It has not been tested on an AlmaLinux 8 host, nor with
SELinux.

## 7. Troubleshooting

| Message | Cause and solution |
|---|---|
| `Permission denied` in `/workspace` | SELinux: add `:Z` to the option `-v` |
| `Illegal instruction` | the processor lacks instructions required by `FEELLGOOD_MARCH`: build the image again with the default value |
| `insufficient UIDs or GIDs available`, `no subuid ranges found` | see the subordinate user IDs in section 2 |
| `no space left on device` | `podman system df` shows the space used, `podman image prune` deletes the intermediate images |
| `SELinux policy is not managed` during the build | harmless: there is no SELinux policy inside a container |

The intermediate images of the build take several GB. `podman image prune` deletes them, but the
next build will have to compile all the libraries again. To remove the image itself:
`podman rmi feellgood:alma8`.
