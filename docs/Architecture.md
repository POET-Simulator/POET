# POET Architecture & Developer Documentation

## 1. Overview & Architectural Philosophy

**POET** (*Potsdam rEactive Transport simulator*) is a high-performance,
MPI-parallel simulation framework coupling physical transport
(diffusion/advection via [tug](../ext/tug)) with geochemical reaction
calculations ([litephreeqc](../ext/litephreeqc)) and surrogate acceleration
models (Distributed Hash Tables, Proximity Interpolation, and AI surrogate
models).

The codebase produces two primary executables:
1. **`poet`**: The distributed MPI reactive transport simulation engine
   orchestrating parallel coupled physics, caching tiers, and geochemical
   computations.
2. **`poet_init`**: The standalone pre-processing CLI tool that compiles
   user-defined R simulation setups into self-contained HDF5 configuration
   archives (`.h5` default) or legacy R serialization archives (`.rds`, `.qs`).

The codebase is structured around modern C++20/C++17 principles emphasizing
**separation of concerns**, **loose coupling**, and **extensibility**:
- **Minimal, Declarative Entry Points**: Both [src/poet.cpp](../src/poet.cpp)
  (~70 lines) and [src/initializer.cpp](../src/initializer.cpp) (~115 lines)
  serve as concise bootstrap entry points, validating CLI options immediately
  before delegating to dedicated orchestrators.
- **Symmetrical Orchestration**: The simulation engine is cleanly split into
  `SimulationMaster` (Rank 0 coordinator) and `SimulationWorker` (distributed
  compute ranks > 0).
- **Decoupled Domain Configurations**: Core physics and chemistry modules depend
  strictly on pure C++ domain models
  ([`src/Transport/DiffusionConfig.hpp`](../src/Transport/DiffusionConfig.hpp)
  and
  [`src/Chemistry/ChemistryConfig.hpp`](../src/Chemistry/ChemistryConfig.hpp)),
  eliminating inverted dependencies on R runtime wrappers or initialization
  classes.
- **Modular Initialization Layer**: High-level problem definitions are parsed by
  single-responsibility initializers
  ([`GridInitializer`](../src/Init/GridInitializer.hpp),
  [`DiffusionInitializer`](../src/Init/DiffusionInitializer.hpp),
  [`ChemistryInitializer`](../src/Init/ChemistryInitializer.hpp)) orchestrated
  by [`InitialList`](../src/Init/InitialList.hpp), performing grid expansion and
  deduplication natively in C++.
- **Explicit State Encapsulation**: A central `SimulationState` manages grid
  properties and data exchange between physical transport and chemical
  reactions, completely preventing circular dependencies.
- **Observer / Hook-driven Execution**: Iteration lifecycles are governed by
  `SimulationLoop`, allowing components (AI predictors, I/O exporters,
  diagnostics) to subscribe via `ISimulationHook`.
- **Multi-Tier Surrogate Pipeline**: Worker-level acceleration is orchestrated
  by `SurrogatePipeline` unifying exact-match caching (L1 DHT) and local
  proximity interpolation (L2 PHT) behind the `IChemistryCache` interface, while
  master-level AI acceleration is decoupled as a lifecycle hook.
- **Test-Driven Architecture**: The entire core is tested with Google Test
  (`GTest::gtest`), allowing in-memory and headless testing without file I/O or
  active MPI clusters.

---

## 2. Layered Architecture Diagram

```mermaid
flowchart TD
    subgraph PREPROC["Preprocessing & Initialization (poet_init)"]
        InitCLI["main() in initializer.cpp<br/>(CLI11 Parser: -o/-n, -s, -r, -q)"]
        InitList["InitialList Orchestrator"]
        GridInit["GridInitializer<br/>(Native Grid Expansion & Deduplication)"]
        DiffInit["DiffusionInitializer<br/>(Boundary & Alpha Processing)"]
        ChemInit["ChemistryInitializer<br/>(Species, Hooks & AI Verification)"]
        BinOutput["Simulation Archive<br/>(.h5 default, .rds, .qs)"]

        InitCLI --> InitList
        InitList --> GridInit
        InitList --> DiffInit
        InitList --> ChemInit
        InitList --> BinOutput
    end

    subgraph CLI_LAYER["Runtime Entry & CLI Layer (poet)"]
        Main["main() in poet.cpp"]
        Parser["CommandLineParser<br/>(CLI11 & Runtime Options)"]
    end

    subgraph ORCHESTRATION["Orchestration Layer"]
        Master["SimulationMaster<br/>(Rank 0 Coordinator)"]
        Worker["SimulationWorker<br/>(Ranks > 0 Workers)"]
    end

    subgraph ENGINE["Core Engine & State Management"]
        Loop["SimulationLoop<br/>(Event & Hook Dispatcher)"]
        State["SimulationState<br/>(Transport & Chemistry Fields)"]
    end

    subgraph HOOKS["Extensible Simulation Hooks"]
        AiHook["AiSurrogateHook<br/>(PRE/POST Chemistry)"]
        OutHook["IterationEndOutputHook<br/>(Snapshot Exporter)"]
        CustomHook["Custom User Hooks..."]
    end

    subgraph SOLVERS["Coupled Solvers & Distribution"]
        Diffusion["DiffusionModule<br/>(tug / BTCS / FTCS)"]
        ChemMaster["ChemistryMaster<br/>(Work Package Orchestrator)"]
        Dispatcher["WorkDispatcher<br/>(Spatial Interleaving & MPI Scheduling)"]
    end

    subgraph WORKERS["Distributed MPI Worker Execution"]
        ChemWorker["SimulationWorker / ChemistryWorker"]
        Pipeline["SurrogatePipeline<br/>(IChemistryCache)"]
        L1Cache["L1: DhtCache (Exact DHT)"]
        L2Cache["L2: PhtCache (Interpolation)"]
        Phreeqc["PhreeqcRunner<br/>(litephreeqc Fallback)"]
    end

    BinOutput -.->|Loaded by| Master
    BinOutput -.->|Metadata to| Worker

    Main --> Parser
    Main -->|Rank == 0| Master
    Main -->|Rank > 0| Worker

    Master --> State
    Master --> Loop
    Master --> Diffusion
    Master --> ChemMaster
    ChemMaster --> Dispatcher

    Loop --> Hooks
    Loop --> Diffusion
    Loop --> ChemMaster

    Dispatcher == MPI Work Packages ==> ChemWorker
    ChemWorker --> Pipeline
    Pipeline --> L1Cache
    Pipeline -->|Miss| L2Cache
    Pipeline -->|Miss| Phreeqc
```

---

## 3. Execution Lifecycle & Entry Points

### 3.1 Pre-processing Lifecycle in `poet_init`
The standalone pre-processor in [`src/initializer.cpp`](../src/initializer.cpp)
compiles R problem scripts into binary simulation archives:
1. **Instant CLI Evaluation**: CLI11 processes command line arguments (`-s` /
   `--setwd`, `-o` / `-n` / `--output`, `-r` / `--rds`, `-q` / `--qs`) before
   booting the R runtime, allowing immediate help displays without
   initialization overhead. Modern HDF5 (`.h5`) is the default output format.
2. **Directory Alignment**: Automatically aligns the active working directory
   with the input script path when requested (`-s`), resolving relative file
   paths predictably.
3. **Embedded Runtime Boot**: Boots an isolated RInside instance and loads
   embedded library helpers.
4. **Subsystem Parsing**: Invokes `InitialList::initializeFromList()` to
   delegate configuration to `GridInitializer`, `DiffusionInitializer`, and
   `ChemistryInitializer`.
5. **Serialization**: Serializes the structured domain data into self-contained
   HDF5 configuration archives via `InitialList::exportHDF5()` (default `.h5`),
   or exports legacy R archives via `InitialList::exportList()` (`.rds`, `.qs`).

### 3.2 Simulation Engine Lifecycle in `poet.cpp`
The application entry point in [`src/poet.cpp`](../src/poet.cpp) is strictly
declarative:
1. Initializes MPI environment via `MPI_Init`.
2. Initializes the embedded R runtime singleton (`RInsidePOET::getInstance()`).
3. Delegates argument parsing and runtime file validation to
   `CommandLineParser::parse()`.
4. Branches based on process rank:
   - **Rank 0**: Instantiates `SimulationMaster`, invokes `master.initialize()`,
     `master.run()`, and `master.finalize()`.
   - **Rank > 0**: Instantiates `SimulationWorker`, invokes
     `worker.initialize()`, and executes `worker.run()`.
5. Cleans up via `MPI_Finalize`.

### 3.3 Simulation Lifecycle Sequence Diagram

```mermaid
sequenceDiagram
    autonumber
    actor Terminal as User / Scheduler
    participant Poet as poet.cpp (main)
    participant CLI as CommandLineParser
    participant Master as SimulationMaster (Rank 0)
    participant Loop as SimulationLoop
    participant State as SimulationState
    participant Worker as SimulationWorker (Rank > 0)
    participant Pipe as SurrogatePipeline

    Terminal->>Poet: mpirun -np N ./poet [args]
    Poet->>CLI: CommandLineParser::parse(...)
    
    alt Rank == 0 (Master)
        Poet->>Master: initialize(params)
        Master->>State: SimulationState(grid, grid)
        Master->>Loop: setTransportStep() & setChemistryStep()
        Master->>Loop: registerHook(AiSurrogateHook, OutputHook)
        
        Poet->>Master: run()
        Master->>Loop: run(timesteps, state)
        
        loop For each Timestep dt
            Loop->>Loop: notify(PRE_TRANSPORT)
            Loop->>State: Transport Step: simulate(dt)
            Loop->>Loop: notify(POST_TRANSPORT)
            
            Loop->>State: syncTransportToChemistry()
            Loop->>Loop: notify(PRE_CHEMISTRY) [AI Prediction]
            
            Loop->>Worker: WorkDispatcher::sendPackages()
            Worker->>Pipe: evaluatePackage(wp, dt)
            Pipe->>Pipe: L1 DHT Lookup (Exact)
            opt L1 Miss
                Pipe->>Pipe: L2 PHT Lookup (Interpolation)
            end
            opt L2 Miss
                Pipe->>Worker: Run litephreeqc
            end
            Worker-->>Loop: WorkDispatcher::recvResults()
            
            Loop->>Loop: notify(POST_CHEMISTRY) [AI Training Data]
            Loop->>State: syncChemistryToTransport()
            Loop->>Loop: notify(ITERATION_END) [Snapshot Export]
        end
        
        Poet->>Master: finalize() (Export timings & break worker loops)
    else Rank > 0 (Workers)
        Poet->>Worker: initialize(params)
        Poet->>Worker: run() (WorkerLoop listening for MPI tags)
        Worker-->>Master: Process work packages until CHEM_BREAK_MAIN_LOOP
    end
    
    Poet->>Terminal: Exit 0
```

---

## 4. Component Deep Dives

### 4.1 State Management: `SimulationState`
- **Header**: [`src/Core/SimulationState.hpp`](../src/Core/SimulationState.hpp)
- **Source**: [`src/Core/SimulationState.cpp`](../src/Core/SimulationState.cpp)

Previously, physical transport and chemical modules directly updated each
other's internal `Field` references, causing tight cyclic coupling.
`SimulationState` resolves this by acting as the single source of truth:
- Encapsulates `transport_field_` and `chemistry_field_`.
- Enforces explicit dimension parity checks during initialization.
- Provides directional, validated synchronization:
  - `syncTransportToChemistry()`: Transfers conserved transported species into
    the reactive chemistry field.
  - `syncChemistryToTransport()`: Writes updated reactive concentrations back
    into the physical transport grid.
  - `updateSpecies(species, source)`: Selectively overwrites specific columns
    (e.g. valid predictions from surrogate models).

### 4.2 Simulation Loop & Extensible Hooks
- **Headers**: [`src/Core/SimulationLoop.hpp`](../src/Core/SimulationLoop.hpp), [`src/Core/ISimulationHook.hpp`](../src/Core/ISimulationHook.hpp)
- **Source**: [`src/Core/SimulationLoop.cpp`](../src/Core/SimulationLoop.cpp)

`SimulationLoop` decouples iteration mechanics from physics and I/O. The
simulation progress fires events defined in `SimulationEvent`:
- `SIMULATION_START`: Fired once before the first iteration.
- `ITERATION_START`: Fired at the beginning of each timestep.
- `PRE_TRANSPORT` / `POST_TRANSPORT`: Bracket the physical diffusion/advection
  solve.
- `PRE_CHEMISTRY` / `POST_CHEMISTRY`: Bracket the geochemical equilibrium
  calculation.
- `ITERATION_END`: Fired after both physics and chemistry are completed and
  states synchronized.
- `SIMULATION_END`: Fired after the final iteration.

Hooks receive an `IterationContext` containing:
- `iteration`: Current 1-based iteration index.
- `max_iterations`: Total number of scheduled timesteps.
- `dt`: Time step size for the current iteration (seconds).
- `current_time`: Accumulated simulation time (seconds).

### 4.3 Distributed Scheduling: `WorkDispatcher`
- **Header**: [`src/Chemistry/WorkDispatcher.hpp`](../src/Chemistry/WorkDispatcher.hpp)
- **Source**: [`src/Chemistry/WorkDispatcher.cpp`](../src/Chemistry/WorkDispatcher.cpp)

To scale geochemistry across multi-node clusters, `WorkDispatcher` manages MPI
work distribution:
- **Dynamic Partitioning**: `calculatePackageSizes(total_cells, wp_size)` slices
  the grid into chunks.
- **Spatial Interleaving / Shuffling**: `shuffleField` and `unshuffleField`
  reorder contiguous spatial cells into interleaved packages. This disperses
  spatially clustered reactions across different workers, balancing compute load
  and avoiding hot spots in the Distributed Hash Table (DHT).
- **Buffer Serialization**: `packBuffer` and `unpackBuffer` pack cell values
  alongside metadata (package size, iteration, `dt`, current simulation time,
  global start index) into contiguous `std::vector<double>` transfer buffers
  with bit-exact precision.

### 4.4 Multi-Tier Surrogate Acceleration: `IChemistryCache` & `SurrogatePipeline`
- **Headers**: [`src/Chemistry/Surrogates/IChemistryCache.hpp`](../src/Chemistry/Surrogates/IChemistryCache.hpp), [`src/Chemistry/Surrogates/SurrogatePipeline.hpp`](../src/Chemistry/Surrogates/SurrogatePipeline.hpp), [`src/Chemistry/Surrogates/AiSurrogateHook.hpp`](../src/Chemistry/Surrogates/AiSurrogateHook.hpp)
- **Sources**: [`src/Chemistry/Surrogates/SurrogatePipeline.cpp`](../src/Chemistry/Surrogates/SurrogatePipeline.cpp), [`src/Chemistry/Surrogates/AiSurrogateHook.cpp`](../src/Chemistry/Surrogates/AiSurrogateHook.cpp)

POET employs multiple tiers of surrogate acceleration:
1. **Worker-Level Multi-Tier Pipeline (`SurrogatePipeline`)**:
   - Implements `IChemistryCache` to provide a unified cache interface.
   - **L1 Exact Cache (`DhtCache`)**: Queries a Distributed Hash Table using
     significant-digit scientific rounding. Returns bit-exact or tolerance-bound
     equilibria.
   - **L2 Proximity Cache (`PhtCache`)**: In case of an L1 miss, evaluates local
     proximity interpolation using simplicial Delaunay/barycentric convex hulls.
   - **Geochemical Fallback (`litephreeqc`)**: If both tiers miss, work items
     are evaluated via the full PHREEQC numerical engine, and the resulting
     equilibria are stored back into the caches.
2. **Master-Level AI Surrogates (`AiSurrogateHook`)**:
   - Decoupled from the engine core through `ISimulationHook`.
   - On `PRE_CHEMISTRY`: Runs batch inference and validation, marking accepted
     cells so workers skip full geochemical calculation.
   - On `POST_CHEMISTRY`: Collects newly computed equilibria as ground-truth
     training targets for online learning.

### 4.5 Domain Configuration & Decoupling
- **Headers**: [`src/Transport/DiffusionConfig.hpp`](../src/Transport/DiffusionConfig.hpp), [`src/Chemistry/ChemistryConfig.hpp`](../src/Chemistry/ChemistryConfig.hpp)

Physical and geochemical modules are completely decoupled from initialization
classes:
- **`DiffusionInit`**: Pure C++ domain configuration encapsulating spatial
  dimensions (`s_x`, `s_y`), grid resolution (`n_cols`, `n_rows`), constant cell
  vectors, transported species names, boundary maps (`tug::Boundary`), inner
  boundaries (`InnerBoundaryMap`), and diffusion alpha fields.
- **`ChemistryInit` & `ChemistryHookFunctions`**: Pure C++ domain configuration
  encapsulating total cell count, database/script strings, redox flags, DHT/PHT
  species lists, and hook callbacks (`dht_fill`, `dht_fuzz`, `interp_pre`,
  `interp_post`).

### 4.6 Modular Initialization Subsystem (`poet_init` & `src/Init/`)
- **Headers**: [`src/Init/GridInitializer.hpp`](../src/Init/GridInitializer.hpp), [`src/Init/DiffusionInitializer.hpp`](../src/Init/DiffusionInitializer.hpp), [`src/Init/ChemistryInitializer.hpp`](../src/Init/ChemistryInitializer.hpp), [`src/Init/InitialList.hpp`](../src/Init/InitialList.hpp)
- **Sources**: [`src/Init/GridInitializer.cpp`](../src/Init/GridInitializer.cpp), [`src/Init/DiffusionInitializer.cpp`](../src/Init/DiffusionInitializer.cpp), [`src/Init/ChemistryInitializer.cpp`](../src/Init/ChemistryInitializer.cpp), [`src/Init/InitialList.cpp`](../src/Init/InitialList.cpp)

The legacy monolithic initialization has been replaced by modular,
single-responsibility components:
- **`GridInitializer`**:
  - Performs native C++ grid expansion (`expandGridNative`), directly mapping
    `PhreeqcMatrix` data into `poet::Field`.
  - Performs native C++ ID deduplication via `std::set<int>` without R runtime
    round-trips (`unique`, `sort`).
  - Reads input files via `std::filesystem::canonical` with descriptive error
    messaging.
- **`DiffusionInitializer`**:
  - Parses outer boundary conditions directly into `tug::Boundary` and inner
    conditions into `InnerBoundaryMap`.
  - Transposes column-major R alpha matrices to row-major order with dimension
    parity verification.
- **`ChemistryInitializer`**:
  - Parses species vectors into `NamedVector<uint32_t>`.
  - Extracts and validates custom hooks, and verifies user AI surrogate scripts
    before runtime boot.
- **`InitialList`**:
  - Coordinates the three initializers (`GridInitializer`, `DiffusionInitializer`,
    `ChemistryInitializer`).
  - Implements native HDF5 serialization (`exportHDF5()`), generating structured
    HDF5 groups (`/Grid`, `/Diffusion`, `/Chemistry`) while preserving complete
    spatial coordinates, raw boundary definitions (`raw_boundaries_`,
    `raw_inner_boundaries_`), and all boundary solution mappings in
    `/Chemistry/PhreeqcIDs` and `/PhreeqcMatrix`.
  - Supports backward-compatible R list round-tripping (`exportList()`,
    `importList()`).

### 4.7 Configuration & I/O Abstraction
- **Headers**: [`src/IO/SimulationConfig.hpp`](../src/IO/SimulationConfig.hpp), [`src/IO/CommandLineParser.hpp`](../src/IO/CommandLineParser.hpp), [`src/IO/IConfigLoader.hpp`](../src/IO/IConfigLoader.hpp), [`src/IO/IOutputSink.hpp`](../src/IO/IOutputSink.hpp), [`src/IO/HDF5Reader.hpp`](../src/IO/HDF5Reader.hpp), [`src/IO/HDF5Writer.hpp`](../src/IO/HDF5Writer.hpp), [`src/IO/XDMFWriter.hpp`](../src/IO/XDMFWriter.hpp), [`src/IO/HDF5Functions.hpp`](../src/IO/HDF5Functions.hpp)

Provides pure C++ interfaces and native implementations for configuration, checkpoints, and output:
- `SimulationConfig`: Native domain model with comprehensive validation
  (`validate()`).
- `CommandLineParser`: Modern CLI11-based command line parsing for `poet`
  runtime parameters, supporting HDF5 setups, `--checkpoint-interval`, `--resume`,
  `--snapshot-interval`, and format flags.
- `HDF5Reader`: Reads simulation problem definitions directly from `.h5` files into
  pure C++ configurations without R runtime dependencies.
- `HDF5Writer` & `XDMFWriter`: Writes compressed, chunked spatial iteration grids
  to `output.h5` and ParaView-compatible `2DCoRectMesh` temporal collections to `output.xdmf`.
- `write_checkpoint` & `read_checkpoint`: Full-state serialization of transport and
  geochemical fields into standalone HDF5 checkpoint archives (`checkpoint_<iter>.hdf5`).
- `IConfigLoader`: Abstract source loader (supporting `.h5`, `.qs2`, `.rds`, `.qs`).
- `IOutputSink`: Abstract destination sink (supporting HDF5/XDMF, R objects, CSV, and
  `NullOutputSink` for headless benchmarking).

#### HDF5 Storage Schema
- **Input Archives (`<setup>.h5`)**:
  - `/Grid`: Discretization (`n_cols`, `n_rows`), physical dimensions (`s_x`, `s_y`), coordinate vectors (`Coordinates/X`, `Coordinates/Y`).
  - `/Diffusion`: Transported species names (`Species`), diffusion constants (`Alpha`), outer boundaries (`Boundaries/<bound>/<species>`), inner boundaries (`InnerBoundaries/<pt>/<species>`).
  - `/Chemistry`: Initial concentrations matrix (`PhreeqcMatrix`), solution IDs (`PhreeqcIDs`, including boundary IDs), database string (`Database`), species lists (`DHT_Species`, `PHT_Species`, `Add_DHT_Species`).
- **Simulation Output (`output.h5` + `output.xdmf`)**:
  - `output.h5`: Chunked datasets organized by iteration and species (e.g., `Iteration_<N>/Chemistry/<species>`), structured for efficient random access and visualization.
  - `output.xdmf`: XML temporal collection describing grid geometry and referencing `output.h5` datasets for direct visualization in ParaView / VisIt.
- **State Checkpoints (`checkpoint_<iter>.hdf5`)**:
  - Self-contained binary snapshots storing full transport and geochemical fields alongside iteration context (`iteration`, `sim_time`, `dt`), allowing exact restart via `poet --resume checkpoint_<iter>.hdf5`.

---

## 5. Developer Guide

### 5.1 How to Implement a Custom Simulation Hook
To add custom logging, online metrics, or custom boundary updates, implement `ISimulationHook` and register it with `SimulationLoop`:

```cpp
#include <Core/ISimulationHook.hpp>
#include <iostream>

class ConvergenceMonitorHook : public poet::ISimulationHook {
public:
  void onEvent(poet::SimulationEvent event,
               const poet::IterationContext &ctx,
               poet::SimulationState &state) override {
    if (event == poet::SimulationEvent::ITERATION_END) {
      const auto &chem = state.getChemistryField();
      double max_ca = 0.0;
      if (state.hasChemistrySpecies("Ca")) {
        for (double val : chem["Ca"]) {
          max_ca = std::max(max_ca, val);
        }
      }
      std::cout << "[Iter " << ctx.iteration << "] Max Ca concentration: "
                << max_ca << std::endl;
    }
  }
};

// Registration in SimulationMaster or custom driver:
// loop->registerHook(poet::SimulationEvent::ITERATION_END,
//                    std::make_shared<ConvergenceMonitorHook>());
```

### 5.2 How to Implement a Custom Chemistry Cache
To test a new caching algorithm (e.g. k-d tree, nearest neighbors, neural cache):

```cpp
#include <Chemistry/Surrogates/IChemistryCache.hpp>
#include <map>

class CustomNearestCache : public poet::IChemistryCache {
public:
  bool lookup(const std::vector<double> &key, poet::ChemistryResult &result) override {
    auto it = cache_.find(key);
    if (it != cache_.end()) {
      stats_.hits++;
      result = it->second;
      return true;
    }
    stats_.misses++;
    return false;
  }

  void store(const std::vector<double> &key, const poet::ChemistryResult &result) override {
    cache_[key] = result;
  }

  void clear() override {
    cache_.clear();
    stats_ = poet::CacheStats{};
  }

  poet::CacheStats getStats() const override {
    return stats_;
  }

private:
  std::map<std::vector<double>, poet::ChemistryResult> cache_;
  poet::CacheStats stats_;
};
```

---

## 6. Testing Strategy

All unit and module tests are implemented using **Google Test** in the [`test/`](../test/) directory.

### Running Tests
Execute the automated test suite via Ninja:
```bash
ninja -C build check
```
Or execute the Google Test binary directly:
```bash
./build/test/testPOET
```

### Running Specific Test Suites
Filter tests by name using the standard Google Test filter flag:
```bash
# Core and state management tests
./build/test/testPOET --gtest_filter="SimulationStateTest.*"
./build/test/testPOET --gtest_filter="SimulationLoopTest.*"
./build/test/testPOET --gtest_filter="CommandLineParserTest.*"

# Initializer subsystem tests
./build/test/testPOET --gtest_filter="GridInitializerTest.*"
./build/test/testPOET --gtest_filter="DiffusionInitializerTest.*"
./build/test/testPOET --gtest_filter="ChemistryInitializerTest.*"

# Chemistry and surrogate pipeline tests
./build/test/testPOET --gtest_filter="SurrogatePipelineTest.*"
./build/test/testPOET --gtest_filter="WorkDispatcherTest.*"
./build/test/testPOET --gtest_filter="DhtCacheTest.*"
```

### Running Benchmark Generation
To compile all benchmark problem scripts into `.h5` configuration files via `poet_init`:
```bash
ninja -C build benchmarks
```

### Bit-Exact Output Verification (`util/compare_h5_r.jl`)
To ensure numerical fidelity between modern HDF5 outputs and legacy R-serialized outputs (or across regression runs), POET provides an automated Julia comparison tool in [`util/compare_h5_r.jl`](../util/compare_h5_r.jl).

The tool parses HDF5 simulation datasets (via `HDF5.jl`) and legacy R outputs (`.qs2`, `.rds`, `.qs` via `RCall.jl`), verifying bit-exact identity and floating-point Unit in the Last Place (ULP) distances across all chemical species:

```bash
# Compare output directories (modern HDF5 output vs legacy R output)
julia util/compare_h5_r.jl build/install/bin/hd5 build/install/bin/base

# Compare a specific iteration with detailed per-species summary
julia util/compare_h5_r.jl build/install/bin/hd5 build/install/bin/base --iteration 100 --verbose

# Specify custom absolute/relative tolerance (defaults to bit-exact eps = 0.0)
julia util/compare_h5_r.jl output.h5 output.rds --tol 1e-12
```

### Writing a New Test Case
Any new `.cpp` file placed into `test/` is automatically discovered by CMake (`file(GLOB ...)`):
```cpp
#include <gtest/gtest.h>
#include <Core/SimulationState.hpp>

TEST(MyNewModuleTest, BasicVerification) {
  // Setup test environment
  // Assert expected behavior
  EXPECT_EQ(1 + 1, 2);
}
```
