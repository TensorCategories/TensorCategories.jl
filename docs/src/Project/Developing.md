# Developing

This page is a step-by-step guide to setting up Julia for working with TensorCategories, first on a local machine and then on a computing cluster, and to building the manual and running the tests. At the end of the setup there are three commands:

- `tc` starts Julia with the registered release of TensorCategories;
- `tcsys` does the same from a precompiled *sysimage*, which starts much faster;
- `tcdev` starts Julia with TensorCategories from a Git checkout, for developing it.

The shell commands use Bash on a Unix-like system.


## Julia environments

Before the setup, we explain how Julia organizes packages, since the setup is built on it.

Julia's package manager Pkg keeps packages, environments and compiled code in the *depot*, by default `~/.julia`. A Pkg *environment* is a directory with a `Project.toml`, which lists the packages one can load with `using`, and a `Manifest.toml`, which records the exact versions of all packages including indirect dependencies. Julia loads only packages that are listed in the `Project.toml` of an environment on its load path. TensorCategories depends on OSCAR, but this does not make `using Oscar` work. OSCAR has to be added to the environment as well.

Pkg adds a package in one of two ways. `Pkg.add` installs a registered release. `Pkg.develop` uses a local checkout, so edits to the checkout take effect when the package is next loaded. Each environment decides this per package.

We use three environments:

- The *default environment*, which Julia uses when no project is given. It is named after the Julia version, for example `@v1.12`. It holds general tools such as Revise, BenchmarkTools and PackageCompiler.
- `tc`, which holds the registered releases of TensorCategories and OSCAR. The commands `tc` and `tcsys` use it.
- `tcdev`, which holds TensorCategories from a Git checkout and the registered release of OSCAR. The command `tcdev` uses it.

Julia's load path contains the active environment followed by the default environment. Packages in the default environment can therefore be loaded from `tc` and `tcdev` as well, and the tools need not be added to every environment. For the same reason, TensorCategories and OSCAR should not be added to the default environment: in an environment that lacks one of them, `using` would silently fall back to the version in the default environment.

Both `tc` and `tcdev` are *shared environments*: the option `--project=@tc` selects the environment in the directory `environments/tc` of the depot, and Pkg creates this directory when the first package is added.


## Setup on a local machine

### Installing Julia

[Juliaup](https://github.com/JuliaLang/juliaup) is the official version manager for Julia. It installs several Julia versions side by side, selects one when Julia starts, and keeps them up to date. Install it with:

```bash
curl -fsSL https://install.julialang.org | sh
```

The installer adds Juliaup to `PATH` in the shell startup files. Reload them with `source ~/.bashrc` or open a new shell.

Juliaup organizes Julia versions in *channels*. The command `julia` starts the version of the default channel, which after installation is `release`. Check this with:

```bash
juliaup status
```

TensorCategories also supports the long-term support version. Install it with:

```bash
juliaup add lts
```

Run a specific channel without changing the default with `julia +lts`.


### Tools

Add the tools to the default environment:

```bash
julia -e 'using Pkg; Pkg.add(["Revise", "BenchmarkTools", "PackageCompiler"])'
```

Each Julia version has its own default environment. Repeat this command with `julia +lts` to have the tools there as well.


### Release environment

Create `tc` with the registered releases of TensorCategories and OSCAR:

```bash
julia --project=@tc -e 'using Pkg; Pkg.add(["TensorCategories", "Oscar"])'
```

Pkg precompiles the packages after adding them. This takes several minutes.


### Development environment

Clone the repository into `~/TensorCategories.jl`. If your checkout is elsewhere, use its absolute path below.

```bash
git clone https://github.com/TensorCategories/TensorCategories.jl.git "$HOME/TensorCategories.jl"
```

Create `tcdev` with TensorCategories from the checkout and OSCAR from the registry:

```bash
julia --project=@tcdev -e 'using Pkg; Pkg.develop(path=expanduser("~/TensorCategories.jl")); Pkg.add("Oscar")'
```

Pkg resolves OSCAR to a release allowed by the compatibility bounds of the checkout.

[Revise](https://timholy.github.io/Revise.jl/stable/) tracks the source files of loaded packages and applies edits to a running Julia session. It has to be loaded before the packages it tracks. Some changes, such as changes of type definitions, may still require a restart of Julia; see the Revise documentation.


### Launchers

The commands `tc` and `tcdev` are short scripts. Each starts Julia in its environment and loads a startup file that lives in the environment directory. Julia does not load such a file automatically, so the scripts pass it with the option `-L`.

Create the startup files. The first command determines the depot: the first entry of `JULIA_DEPOT_PATH` if this variable is set, and `~/.julia` otherwise.

```bash
depot="${JULIA_DEPOT_PATH:-$HOME/.julia}"; depot="${depot%%:*}"
echo 'using TensorCategories, Oscar' > "$depot/environments/tc/startup.jl"
printf 'using Revise\nusing TensorCategories, Oscar\n' > "$depot/environments/tcdev/startup.jl"
```

Create the directory `~/bin` with `mkdir -p "$HOME/bin"` and save the following script as `~/bin/tc`:

```bash
#!/usr/bin/env bash
depot="${JULIA_DEPOT_PATH:-$HOME/.julia}"; depot="${depot%%:*}"
exec julia --project=@tc -L "$depot/environments/tc/startup.jl" "$@"
```

Save the same script with `tc` replaced by `tcdev` in both places as `~/bin/tcdev`. The second line of each script determines the depot as above. Make both executable:

```bash
chmod +x "$HOME/bin/tc" "$HOME/bin/tcdev"
```

Add `export PATH="$HOME/bin:$PATH"` to `~/.bashrc` and reload it with `source ~/.bashrc`.

Now `tc` starts an interactive session with the release, and `tcdev` one with the checkout. The `"$@"` passes all arguments to Julia, so `tc` and `tcdev` also run Julia files and commands:

```bash
tcdev -e 'println(pkgdir(TensorCategories))'
```


### Sysimage

Loading TensorCategories and OSCAR, and the first call of many functions, take time because Julia compiles code. [PackageCompiler](https://julialang.github.io/PackageCompiler.jl/stable/) can store this compiled code in a *sysimage*, a file from which Julia starts with the packages already loaded. This helps most when many Julia processes are started, for example in parallel computations on a cluster.

A sysimage contains fixed versions of its packages. It therefore belongs to the release environment `tc`. A sysimage containing TensorCategories would hide the edits to the checkout in `tcdev`.

We store the sysimage as `tc.so` in the directory of `tc`, next to its startup file. Start Julia in `tc`:

```bash
JULIA_NUM_THREADS=2 julia --project=@tc
```

PackageCompiler runs the example computations in a separate Julia process, which takes its number of threads from the variable `JULIA_NUM_THREADS`. Many loops of TensorCategories, for example in the computation of Drinfeld centers, run in several threads only if Julia has more than one thread; with two threads their code is compiled as well.

Build the sysimage; `dirname(Base.active_project())` is the directory of `tc`:

```julia-repl
julia> using PackageCompiler, TensorCategories

julia> create_sysimage(
           ["TensorCategories", "Oscar"];
           sysimage_path = joinpath(dirname(Base.active_project()), "tc.so"),
           precompile_execution_file = joinpath(pkgdir(TensorCategories),
               "sysimage", "warmup.jl"),
       )
```

PackageCompiler runs the `precompile_execution_file` and compiles every method it calls into the sysimage. The file `sysimage/warmup.jl` of the package calls the principal operations once on small examples: skeletal and concrete categories, the pentagon and hexagon checks, F- and R-symbols, modular data, numerical categories, and all steps of the computation of a Drinfeld center: the simple objects, the splitting field, the skeleton and the certificates. Calls not covered by it are still compiled when they first occur. The build takes a while.

The extension `.so` is for Linux; use `.dylib` on macOS and `.dll` on Windows.

The packages in a sysimage keep the versions it was built with, even after `Pkg.update()` in `tc`. We therefore start the sysimage with a script of its own, so that `tc` always uses the versions in the environment. Save the following as `~/bin/tcsys` and make it executable with `chmod +x "$HOME/bin/tcsys"`:

```bash
#!/usr/bin/env bash
depot="${JULIA_DEPOT_PATH:-$HOME/.julia}"; depot="${depot%%:*}"
exec julia --project=@tc --sysimage="$depot/environments/tc/tc.so" \
    -L "$depot/environments/tc/startup.jl" "$@"
```

The packages are already compiled into the sysimage, so the `using` in the startup file returns quickly.


### Updating

Update the Julia versions with:

```bash
juliaup update
```

Update the release environment with:

```bash
julia --project=@tc -e 'using Pkg; Pkg.update()'
```

Then rebuild the sysimage as above, since it still contains the old versions.

Update the checkout with Git, for example with `git pull` in `~/TensorCategories.jl`. Then update the development environment:

```bash
julia --project=@tcdev -e 'using Pkg; Pkg.update()'
```

This updates OSCAR and the other registered packages and takes changed dependencies of the checkout into account. It does not change the checkout itself.


## Setup on a cluster

On a computing cluster, three things change.

- The depot should usually live on the parallel file system; see the [guidelines of Julia on HPC Clusters](https://juliahpc.github.io/user_gettingstarted/#place_the_julia_depot_on_the_parallel_file_system).
- Compiled code is machine code for a *CPU target*. By default, Julia compiles packages for the CPU of the machine that compiles them, and with Julia 1.12 and earlier PackageCompiler does the same for a sysimage. When the nodes have different CPUs, such code may fail on some of them.
- Login nodes are shared by all users and often limit CPU time and memory. Precompiling packages and building a sysimage are better done on a compute node.

We describe the setup for the release environment `tc` and the commands `tc` and `tcsys`, which is what computations on a cluster need. The development environment can be added as on a local machine.


### CPU targets

The environment variable [`JULIA_CPU_TARGET`](https://docs.julialang.org/en/v1/manual/environment-variables/#JULIA_CPU_TARGET) selects the CPU targets for which Julia compiles. It accepts a list of several targets; see also the [Julia on HPC Clusters FAQ](https://juliahpc.github.io/user_faq/#how_can_i_force_julia_to_compile_code_for_a_heterogeneous_cluster). We choose a set of partitions and list a generic target together with the CPU targets of their nodes.

On a SLURM cluster, print the CPU name of the nodes of a partition `PART` with:

```bash
srun --partition=PART --nodes=1 --ntasks=1 --cpus-per-task=1 --time=00:00:30 --mem=8G \
julia -e 'println(Sys.CPU_NAME)'
```

For the [RPTU cluster Elwetritsch](https://hpc.rz.rptu.de/elwetritsch/hardware.shtml), some partitions and their CPU names are:

| partition                | CPU name       |
| -----------              | --------       |
| haswell-256, haswell-64s | haswell        |
| skylake-96, skylake-384  | skylake-avx512 |
| epyc-256                 | znver2         |
| epyc-768                 | znver5         |

The AMD EPYC processors of type `znver5` support all instructions of type `znver2`, and some more, such as AVX-512. To use both EPYC partitions, we set

```bash
JULIA_CPU_TARGET="generic;znver2,clone_all;znver5,clone_all"
```

The targets are separated by `;`. Julia compiles all code for the first target, `generic`, which runs on every x86-64 CPU. The option `clone_all` makes Julia compile a further copy of all functions for `znver2` and one for `znver5`. When code is loaded, Julia uses the copy for the best target that the CPU supports, so the nodes of each EPYC partition use the instructions of their CPU. The compiled files become larger and take longer to build. Since the generic code runs everywhere, the CPU of the node that compiles does not matter.

The following steps use this example.


### Steps

On the login node, put the following in `~/.bashrc`, with the first path replaced by a location on the parallel file system, and reload it with `source ~/.bashrc`. The variable `JULIA_CPU_TARGET` has to be set before any package is added, since precompiled packages keep the targets they were compiled for.

```bash
export JULIA_DIR="/path/on/parallel/filesystem/julia"
export JULIA_DEPOT_PATH="$JULIA_DIR/depot"
export JULIAUP_DEPOT_PATH="$JULIA_DIR/juliaup-depot"
export JULIA_CPU_TARGET="generic;znver2,clone_all;znver5,clone_all"
export PATH="$HOME/bin:$PATH"
```

Still on the login node, install Juliaup into the chosen location and reload `~/.bashrc`:

```bash
curl -fsSL https://install.julialang.org | sh -s -- --path "$JULIA_DIR/juliaup"
source ~/.bashrc
```

Request an interactive shell on a compute node:

```bash
srun --partition=epyc-256 --ntasks=1 --cpus-per-task=16 --mem=32G --time=03:00:00 --pty bash
```

In this session, add PackageCompiler to the default environment and create the release environment:

```bash
julia -e 'using Pkg; Pkg.add("PackageCompiler")'
julia --project=@tc -e 'using Pkg; Pkg.add(["TensorCategories", "Oscar"])'
```

Create the startup file of `tc` with the first two commands in [Launchers](#Launchers), and the scripts `~/bin/tc` and `~/bin/tcsys` exactly as in [Launchers](#Launchers) and [Sysimage](#Sysimage). Then build the sysimage. PackageCompiler does not read `JULIA_CPU_TARGET`, so the call passes it as `cpu_target`:

```bash
JULIA_NUM_THREADS=2 julia --project=@tc
```

```julia-repl
julia> using PackageCompiler, TensorCategories

julia> create_sysimage(
           ["TensorCategories", "Oscar"];
           sysimage_path = joinpath(dirname(Base.active_project()), "tc.so"),
           precompile_execution_file = joinpath(pkgdir(TensorCategories),
               "sysimage", "warmup.jl"),
           cpu_target = ENV["JULIA_CPU_TARGET"],
       )
```

Leave Julia and then the interactive shell with `exit`. Computations now run as batch jobs on both EPYC partitions. A job script `job.sh` that runs a Julia script `computation.jl` looks like this:

```bash
#!/usr/bin/env bash
#SBATCH --partition=epyc-256,epyc-768
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
tcsys computation.jl
```

Submit it with `sbatch job.sh`. By default, SLURM passes the environment of the submitting shell to the job, so `tcsys` and the Julia variables are available there.

To update, request an interactive shell as above, run `Pkg.update()` in `tc`, and rebuild the sysimage with the call above.


## Building documentation

Build the manual from the repository root in the dedicated environment `docs/Project.toml`. Initialize this environment once:

```bash
cd "$HOME/TensorCategories.jl"
julia --project=docs --startup-file=no -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()'
```

Then build the manual with:

```bash
julia --project=docs --startup-file=no docs/make.jl
```

The generated site is written to `docs/build/`. To view it locally, serve that directory:

```bash
python3 -m http.server 8000 --bind 127.0.0.1 --directory docs/build
```

Then open [http://localhost:8000](http://localhost:8000). Stop the server
with Ctrl+C.

Alternatively, build with `julia --project=docs --startup-file=no docs/make.jl local`
and open `docs/build/index.html` directly. The `local` argument disables pretty
URLs so relative links work when opening files directly.

Ordinary builds do not deploy. CI passes `deploy` explicitly and Documenter
decides whether its deployment conditions are satisfied.

### Viewing documentation built on a remote machine

Copy the built documentation to the local machine:

```bash
rsync -avz --delete remote:~/TensorCategories.jl/docs/build/ tc-docs/
```

Serve the copied site from the directory containing `tc-docs`:

```bash
python3 -m http.server 8000 --bind 127.0.0.1 --directory tc-docs
```

Then open [http://localhost:8000](http://localhost:8000).

For convenience, save a script `serv.sh` inside `tc-docs` for starting the server:

```bash
#!/usr/bin/env bash
cd -- "$(dirname -- "$0")"
exec python3 -m http.server 8000 --bind 127.0.0.1
```

Save a script `pull.sh` in the same directory to update the documentation:

```bash
#!/usr/bin/env bash
cd -- "$(dirname -- "$0")"
rsync -avz --delete --exclude='/pull.sh' --exclude='/serv.sh' remote:~/TensorCategories.jl/docs/build/ .
```

Make both scripts executable with `chmod +x tc-docs/serv.sh tc-docs/pull.sh`.

### Documentation checks

Documentation examples are executable. Named `@example` blocks share state
within a page.

The build treats warnings as failures, including broken internal references and
failed examples, and it fails if an example's output is rendered unformatted.
Not every docstring has to appear in the manual: the API reference lists the
principal public operations, and the manual pages explain the mathematical
hypotheses and conventions. Use Julia help mode, for example `?center`, and
`methods(center)` to inspect exact signatures in the installed version.

## Tests

Run the quick or the full test suite of the checkout in `tcdev`:

```bash
TENSORCATEGORIES_TEST_SUITE=quick tcdev -e 'using Pkg; Pkg.test("TensorCategories")'
tcdev -e 'using Pkg; Pkg.test("TensorCategories")'
```

The default suite is full. GitHub Actions runs the quick suite on every push and pull request, and the full suite with coverage for each release tag and on manual start. `Pkg.test` installs the test dependencies in a temporary environment, so they need not be added to `tcdev`.
