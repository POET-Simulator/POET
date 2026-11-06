# POET

**NOTE: GFZ is migrating its domain from <gfz-potsdam.de> to <gfz.de>.
This should be finalized by the end of 2025. We adopt the NEW domain
in all the links given below. If you encounter 'unreachable address'
try the OLD domain.**

[POET](https://doi.org/10.5281/zenodo.4757913) is a coupled reactive
transport simulator implementing a parallel architecture and a fast,
original MPI-based Distributed Hash Table.

![POET's Coupling Scheme](./docs/POET_scheme.svg)

## Parsed Code Documentation

A parsed version of POET's documentation can be found at [Gitlab
pages](https://naaice.git-pages.gfz.de/poet).

## Architecture & Internal Design

POET features a modular, decoupled C++20 architecture designed for high maintainability, extensibility, and testability:
- **Declarative Entry Points**: `src/poet.cpp` and `src/initializer.cpp`
  delegate immediately to dedicated orchestrators with instantaneous CLI option
  parsing.
- **Modular Preprocessing (`poet_init`)**: Dedicated CLI tool backed by
  single-responsibility initializers (`GridInitializer`, `DiffusionInitializer`,
  `ChemistryInitializer`) performing native C++ grid expansion and
  deduplication.
- **Decoupled Domain Models**: Pure C++ configurations (`DiffusionConfig.hpp`,
  `ChemistryConfig.hpp`) eliminate circular dependencies between initialization
  and the transport/chemistry engines.
- **Decoupled State Management**: `SimulationState` coordinates physical
  transport and chemical reactions with directional, explicit synchronization.
- **Hook-driven Simulation Loop**: `SimulationLoop` manages the execution phases
  and notifies lifecycle hooks (`ISimulationHook`) for AI surrogates and
  iteration snapshot exports.
- **Multi-Tier Surrogate Pipeline**: Worker-level acceleration orchestrated via
  `SurrogatePipeline` unifying exact-match caching (L1 DHT) and local proximity
  interpolation (L2 PHT) behind `IChemistryCache` with geochemical fallback to
  `litephreeqc`.
- **Distributed Scheduling**: Work distribution via `WorkDispatcher` with
  spatial interleaving to prevent DHT hot spots and ensure dynamic load
  balancing.

For full architectural diagrams, execution sequences, and developer guides, please see [POET Architecture Documentation](docs/Architecture.md).

## External Libraries

The following external libraries are shipped or integrated with POET:

- **CLI11** - <https://github.com/CLIUtils/CLI11> (fetched via CMake FetchContent)
- **HighFive** - Header-only C++ HDF5 interface <https://github.com/highfive-devs/highfive> (fetched via CMake FetchContent)
- **tinyxml2** - XML parser for XDMF visualization <https://github.com/leethomason/tinyxml2> (system package or fetched via CMake FetchContent)
- **litephreeqc**: IPhreeqc
   (<https://github.com/usgs-coupled/iphreeqc>) with patches from
   GFZ/UP: <https://git.gfz.de/naaice/litephreeqc>
- **tug** - <https://git.gfz.de/naaice/tug>

## Installation

### Requirements

To compile POET you need following software to be installed:

- C/C++ compiler (tested with GCC)
- MPI-Implementation (tested with OpenMPI and MVAPICH)
- CMake 3.20+
- HDF5 C libraries and headers (e.g. `libhdf5-dev`)
- Eigen3 3.4+ (required by `tug`)
- *optional*: `libzstd-dev`, `libblosc-dev` (for high-throughput modern HDF5 compression)
- *optional*: `tinyxml2` (`libtinyxml2-dev`, automatically fetched if absent)
- *optional*: `doxygen` with `dot` bindings for documentation
- R language and environment including headers or `-dev` packages
  (distro dependent)

The following R packages (and their dependencies) must also be
installed:

- [Rcpp](https://cran.r-project.org/web/packages/Rcpp/index.html)
- [RInside](https://cran.r-project.org/web/packages/RInside/index.html)
- [qs](https://cran.r-project.org/web/packages/qs/index.html)
- [qs2](https://cran.r-project.org/web/packages/qs2/index.html)
This can be simply achieved by issuing the following commands:

```sh
# start R environment
$ R

# install R dependencies (case sensitive!)
> install.packages(c("Rcpp", "RInside","qs","qs2"))
> q(save="no")
```

### Clone the repository

POET can be anonimously cloned from this repo over https. Make sure to 
also download the submodules:

```sh
git clone --recurse-submodules https://git.gfz.de/naaice/poet.git
```
The `--recurse-submodules` option is a shorthand for:
```sh
cd poet
git submodule init && git submodule update
```

### Compiling source code

POET is built with CMake. You can generate Makefiles by running the
usual:

```sh
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
```

This will create the directory `build` and processes the CMake files
and generate Makefiles from it. You're now able to run `make` to start
build process.

If everything went well you'll find the executables at
`build/src/poet`, but it is recommended to install the POET project
structure to a desired `CMAKE_INSTALL_PREFIX` with `make install`.

During the generation of Makefiles, various options can be specified
via `cmake -D <option>=<value> [...]`. Currently, there are the
following available options:

- **POET_PREPROCESS_BENCHS**=*boolean* - enables preprocessing of
  predefined models/benchmarks via `poet_init`. Defaults to *ON*.
- **POET_ENABLE_TESTING**=*boolean* - enables building the Google Test
  suite (`testPOET`). Defaults to *OFF*.
- **BUILD_DOC**=*boolean* - enables generating documentation with
  Doxygen. Defaults to *OFF*.
  
### Example: Build from scratch

Assuming that only the C/C++ compiler, MPI libraries, R runtime
environment and CMake have been installed, POET can be installed as
follows:

```sh
# start R environment
$ R

# install R dependencies
> install.packages(c("Rcpp", "RInside","qs","qs2"))
> q(save="no")

# cd into POET project root
$ cd <POET_dir>

# Build process
$ mkdir build && cd build
$ cmake -DCMAKE_INSTALL_PREFIX=/home/<user>/poet -DCMAKE_BUILD_TYPE=Release ..
$ make -j<max_numprocs>
$ make install
```

This will install a POET project structure into `/home/<user>/poet`
which is called hereinafter `<POET_INSTALL_DIR>`. With this version of
POET we **do not recommend** to install to hierarchies like
`/usr/local/` etc.

The correspondending directory tree would look like this:

```sh
poet
├── bin
│   ├── poet
│   └── poet_init
└── share
    └── poet
        ├── barite
        │   ├── barite_200.h5
        │   ├── barite_200_rt.R
        │   ├── barite_het.h5
        │   └── barite_het_rt.R
        ├── dolo
        │   ├── dolo_inner_large.h5
        │   ├── dolo_inner_large_rt.R
        │   ├── dolo_interp.h5
        │   └── dolo_interp_rt.R
        └── surfex
            ├── PoetEGU_surfex_500.h5
            └── PoetEGU_surfex_500_rt.R
```

With the installation of POET, two executables are provided: 
  - `poet_init` - a preprocessor to compile R problem scripts into self-contained
    simulation archives (`.h5` default, or legacy `.rds`/`.qs`)
  - `poet` - the distributed MPI simulation engine to run coupled reactive
    transport simulations

Preprocessed benchmarks can be found in the `share/poet` directory
with an according *runtime* setup (`*_rt.R`).

## Defining a Model & Preprocessing (`poet_init`)

In order to provide a model to POET, you set up an R problem script defining
grid geometry, diffusion properties, and chemistry. This script is then compiled
by `poet_init` into a binary simulation archive. Which parameters are required can
be found in the [Wiki](https://git.gfz.de/naaice/poet/-/wikis/Initialization).
We try to keep the document up-to-date. However, if you encounter
missing information or need help, please get in touch with us via the
issue tracker or E-Mail.

`poet_init` is invoked as follows:

```sh
./poet_init [OPTIONS] <script.R>
```

where options include:

- **`-o, --output, -n, --name <file>`**: Name of the output file without
  extension (defaults to the input script name in the current directory with
  extension `.h5`).
- **`-s, --setwd`**: Set the working directory to the directory of the input
  script (to resolve relative file paths for databases, PQC input files, etc.).
- **`-r, --rds`**: Save serialized setup as legacy `.rds` file instead of `.h5`.
- **`-q, --qs`**: Save serialized setup as legacy `.qs` file instead of `.h5`.

## Running Simulations (`poet`)

POET executes reactive transport simulations using the initial setup generated by
`poet_init` and a runtime R script:

```sh
mpirun -np <num_ranks> ./poet [OPTIONS] <runtime_script.R> <init_file.h5> <out_dir>
```

where:
- **`runtime_script.R`**: Runtime configuration script (defining timesteps, iteration count, etc.)
- **`init_file.h5`**: Initial simulation archive prepared by `poet_init` (`.h5` default, or `.rds`/`.qs`)
- **`out_dir`**: Output directory where simulation results, metadata, and logs are stored

### Command Line Options

The following parameters can be passed to `poet`:

| Option | Value | Default | Description |
|---|---|---|---|
| **`-w, --work-package-size`** | _1..n_ | `32` | Work package size distributed to MPI chemistry workers |
| **`-P, --progress`** | | `OFF` | Display progress bar during geochemical calculations |
| **`--snapshot-interval`** | _0..n_ | `0` | Save iteration concentration states every N iterations (`0` = only final state) |
| **`--compression`** | _deflate \| none \| zstd \| blosc_ | `deflate` | HDF5 output compression algorithm. `zstd` and `blosc` are dynamically available if compiled with their respective development libraries. |
| **`--compression-level`** | _1..19_ | `3` | Compression level (1–9 for deflate/blosc, 1–19 for zstd) |
| **`--checkpoint-interval`** | _0..n_ | `0` | Save full-state serialization checkpoint to `<out_dir>/checkpoint_<N>.hdf5` every N iterations (`0` = disabled) |
| **`--resume`** | _file.hdf5_ | | Resume simulation directly from a saved HDF5 checkpoint archive |
| **`--dht`** | | `OFF` | Enable Distributed Hash Table (DHT) L1 exact caching |
| **`--dht-size`** | _1..n_ | `1500` | DHT size per process in Megabytes |
| **`--dht-snaps`** | _0..2_ | `0` | DHT snapshots: `0` = disabled, `1` = after simulation, `2` = after each iteration |
| **`--interp`** | | `OFF` | Enable Proximity Hash Table (PHT) local interpolation |
| **`--interp-size`** | _1..n_ | `100` | Size of PHT interpolation table per process in Megabytes |
| **`--interp-min`** | _1..n_ | `5` | Minimum entries in PHT bucket needed to start interpolation |
| **`--interp-bucket-entries`** | _1..n_ | `20` | Maximum entries to store in one PHT bucket |
| **`--ai-surrogate`** | | `OFF` | Enable AI surrogate chemistry accelerator |
| **`--rds`** | | `OFF` | Output simulation results as legacy R `.rds` files instead of default HDF5/XDMF |
| **`--qs`** | | `OFF` | Output simulation results as legacy R `.qs` files instead of default HDF5/XDMF |

#### Additions to `--dht-snaps`

Following values can be set:
- _0_ = snapshots are disabled (default)
- _1_ = only stores snapshot at the end of the simulation with name `<out_dir>/dht_snapshot.dht`
- _2_ = stores snapshot at the end and after each iteration in `<out_dir>/iter_<n>.dht`

### Output Files & ParaView Visualization

By default, POET generates native HDF5 output and XDMF 3.0 metadata:
- **`<out_dir>/output.h5`**: Contains all exported species fields under
  `/Species/<species>` with an extensible temporal dimension (`[Time, ...spatial_dims]`),
  Deflate compression, Shuffle filter, and chunking, alongside metadata in `/Meta` and
  wall-clock performance metrics under `/Timings`.
- **`<out_dir>/output.xdmf`**: Temporal collection referencing `output.h5` via HyperSlabs. Open
  this file directly in **ParaView** to inspect 1D, 2D, or 3D spatial distributions and
  temporal evolution of chemical and transport species.
  *(Note: In ParaView's "Open Data With..." dialog, always select **`XDMF Reader`** rather than `Xdmf3 Reader S/T`. ParaView's Xdmf3 implementation contains an upstream bug with temporal HyperSlab arrays).*
- **`<out_dir>/checkpoint_<k>.hdf5`**: Full-state checkpoint files (when
  `--checkpoint-interval` is enabled) storing all grid, chemistry, and
  transport fields to allow resuming via `--resume`.

### Bit-Exact Output Verification (`util/compare_h5_r.jl`)

To verify numerical parity between modern HDF5 outputs and legacy R-serialized outputs (or across regression runs), POET provides an automated Julia comparison tool in [`util/compare_h5_r.jl`](util/compare_h5_r.jl):

```sh
# Compare HDF5 output against legacy R output directory
julia util/compare_h5_r.jl <h5_out_dir> <legacy_r_dir>

# Compare specific iteration with detailed species metrics
julia util/compare_h5_r.jl <h5_out_dir> <legacy_r_dir> --iteration 100 --verbose
```

### Examples

#### Example 1: Running from scratch

We will continue the above installation example and start a simulation with
*barite_het*, whose simulation files can be found in
`<POET_INSTALL_DIR>/share/poet/barite/barite_het*`. As transport a
heterogeneous diffusion is used. It is a small 2D grid (2x5 cells),
simulating 50 time steps with a time step size of 100 seconds. To
start the simulation with 4 processes, `cd` into your previously
installed POET directory `<POET_INSTALL_DIR>/bin` and run:

```sh
cp ../share/poet/barite/barite_het* .
mpirun -n 4 ./poet barite_het_rt.R barite_het.h5 output
```

After a finished simulation all data generated by POET will be found
in the directory `output` (`output.h5` and `output.xdmf`).

#### Example 2: Running with DHT caching and snapshots

You might want to use the DHT to cache previously simulated data and
reuse them in further time-steps. Append `--dht` to the options
of POET to activate DHT usage. Also, to produce a DHT snapshot after each
iteration, append `--dht-snaps=2`:

```sh
mpirun -n 4 ./poet --dht --dht-snaps=2 barite_het_rt.R barite_het.h5 output
```

#### Example 3: Preparing Environment and Running with AI surrogate

To run the AI surrogate, you need to install the R package `keras3`. The
compilation process of POET remains the same as shown above.

In the following code block, the installation process on the Turing Cluster is
shown. `miniconda` is used to create a virtual environment to install
tensorflow/keras. Please adapt the installation process to your needs.

<!-- Start an R interactive session and install the required packages: -->

```sh
# First, install the required R packages
R -e "install.packages('keras3', repos='https://cloud.r-project.org/')"

# manually create a virtual environment to install keras/python using conda, 
# as this is somehow broken on the Turing Cluster when using the `keras::install_keras()` function
cd poet

# create a virtual environment in the .ai directory with python 3.11
conda create -p ./.ai python=3.11
conda activate ./.ai

# install tensorflow and keras
pip install keras tensorflow[and-cuda]

# add conda's python path to the R environment
# make sure to have the conda environment activated
echo -e "RETICULATE_PYTHON=$(which python)\n" >> ~/.Renviron
```

After setting up the R environment, recompile POET and you're ready to run the AI
surrogate:

```sh
cd <installation_dir>/bin

# copy the benchmark files to the installation directory
cp <project_root_dir>/bench/barite/{barite_50ai*,db_barite.dat,barite.pqi} .

# preprocess the benchmark (produces barite_50ai.h5)
./poet_init barite_50ai.R

# run POET with AI surrogate and GPU utilization
srun --gres=gpu -N 1 -n 12 ./poet --ai-surrogate barite_50ai_rt.R barite_50ai.h5 output
```

Keep in mind that the AI surrogate is currently not stable or might also not
produce any valid predictions.

## About the usage of MPI_Wtime()

Implemented time measurement functions uses `MPI_Wtime()`. Some
important information from the OpenMPI Man Page:

For example, on platforms that support it, the clock_gettime()
function will be used to obtain a monotonic clock value with whatever
precision is supported on that platform (e.g., nanoseconds).

## Additional functions for the AI surrogate

The AI surrogate can be activated for any benchmark and is by default
initiated as a sequential keras model with three hidden layer of depth
48, 96, 24 with relu activation and adam optimizer. All functions in
`ai_surrogate_model.R` can be overridden by adding custom definitions
via an R file in the input script. This is done by adding the path to
this file in the input script. Simply add the path as an element
called `ai_surrogate_input_script` to the `chemistry_setup` list.
Please use the global variable `ai_surrogate_base_path` as a base path
when relative filepaths are used in custom funtions.

**There is currently no default implementation to determine the
validity of predicted values.** This means, that every input script
must include an R source file with a custom function
`validate_predictions(predictors, prediction)`. Examples for custom
functions can be found for the barite_200 benchmark

The functions can be defined as follows:

`validate_predictions(predictors, prediction)`: Returns a boolean
index vector that signals for each row in the predictions if the
values are considered valid. Can eg. be implemented as a mass balance
threshold between the predictors and the prediction.

`initiate_model()`: Returns a keras model. Can be used to load
pretrained models.

`preprocess(df, backtransform = FALSE, outputs = FALSE)`: Returns the
scaled/transformed/backtransformed dataframe. The `backtransform` flag
signals if the current processing step is applied to data that's
assumed to be scaled and expects backtransformed values. The `outputs`
flag signals if the current processing step is applied to the output
or tatget of the model. This can be used to eg. skip these processing
steps and only scale the model input.

`training_step (model, predictor, target, validity)`: Trains the model
after each iteration. `validity` is the bool index vector given by
`validate_predictions` and can eg. be used to only train on values
that have not been valid predictions.
