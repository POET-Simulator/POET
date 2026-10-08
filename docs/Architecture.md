# POET Architecture & Developer Documentation

## 1. Overview & Architectural Philosophy

**POET** (*Potsdam rEactive Transport simulator*) is a high-performance, MPI-parallel simulation framework coupling physical transport (diffusion/advection via [tug](file:///home/max/repo/poet/ext/tug)) with geochemical reaction calculations ([litephreeqc](file:///home/max/repo/poet/ext/litephreeqc)) and surrogate acceleration models (Distributed Hash Tables, Proximity Interpolation, and AI surrogate models).

The codebase is structured around modern C++20 principles emphasizing **separation of concerns**, **loose coupling**, and **extensibility**:
- **Minimal Entry Point**: [src/poet.cpp](file:///home/max/repo/poet/src/poet.cpp) serves as a concise, declarative bootstrap script (~70 lines), delegating orchestration immediately to dedicated master and worker entities.
- **Symmetrical Orchestration**: The simulation is cleanly split into `SimulationMaster` (Rank 0 coordinator) and `SimulationWorker` (distributed compute ranks > 0).
- **Explicit State Encapsulation**: A central `SimulationState` manages grid properties and data exchange between physical transport and chemical reactions, completely preventing circular dependencies.
- **Observer / Hook-driven Execution**: Iteration lifecycles are governed by `SimulationLoop`, allowing components (AI predictors, I/O exporters, diagnostics) to subscribe via `ISimulationHook`.
- **Abstract Acceleration & Caching**: Worker-level acceleration is unified behind the `IChemistryCache` interface, while master-level AI acceleration is decoupled as a lifecycle hook.
- **Test-Driven Architecture**: The entire core is tested with Google Test (`GTest::gtest`), allowing in-memory and headless testing without file I/O or active MPI clusters.

---

## 2. Layered Architecture Diagram

```mermaid
flowchart TD
    subgraph CLI_LAYER["Entry & CLI Layer"]
        Main["main() in poet.cpp"]
        Parser["CommandLineParser<br/>(CLI11 & R Input Parsing)"]
    end

    subgraph ORCHESTRATION["Orchestration Layer"]
        Master["SimulationMaster<br/>(Rank 0 Coordinator)"]
        Worker["SimulationWorker<br/>(Ranks > 0 Workers)"]
    end

    subgraph ENGINE["Core Engine & State Management"]
        Loop["SimulationLoop<br/>(Event/Hook Dispatcher)"]
        State["SimulationState<br/>(Transport & Chemistry Fields)"]
    end

    subgraph HOOKS["Extensible Simulation Hooks"]
        AiHook["AiSurrogateHook<br/>(PRE/POST Chemistry)"]
        OutHook["IterationEndOutputHook<br/>(Snapshot Exporter)"]
        CustomHook["Custom User Hooks..."]
    end

    subgraph SOLVERS["Coupled Solvers & Distribution"]
        Diffusion["DiffusionModule<br/>(tug / BTCS / FTCS)"]
        Dispatcher["WorkDispatcher<br/>(Spatial Interleaving & MPI Scheduling)"]
    end

    subgraph WORKERS["Distributed MPI Worker Execution"]
        ChemWorker["ChemistryWorker / WorkerLoop"]
        Cache["IChemistryCache<br/>(DHT / PHT Interpolation)"]
        Phreeqc["PhreeqcRunner<br/>(litephreeqc)"]
    end

    Main --> Parser
    Main -->|Rank == 0| Master
    Main -->|Rank > 0| Worker

    Master --> State
    Master --> Loop
    Loop --> Hooks
    Loop --> Diffusion
    Loop --> Dispatcher

    Dispatcher == MPI Messages ==> ChemWorker
    ChemWorker --> Cache
    ChemWorker --> Phreeqc
```

---

## 3. Execution Lifecycle & Entry Point

### 3.1 Bootstrap in `poet.cpp`
The application entry point in [src/poet.cpp](file:///home/max/repo/poet/src/poet.cpp) is strictly declarative:
1. Initializes MPI environment via `MPI_Init`.
2. Initializes the embedded R runtime singleton (`RInsidePOET::getInstance()`).
3. Delegates argument parsing and runtime file validation to `CommandLineParser::parse()`.
4. Branches based on process rank:
   - **Rank 0**: Instantiates `SimulationMaster`, invokes `master.initialize()`, `master.run()`, and `master.finalize()`.
   - **Rank > 0**: Instantiates `SimulationWorker`, invokes `worker.initialize()`, and executes `worker.run()`.
5. Cleans up via `MPI_Finalize`.

### 3.2 Lifecycle Sequence Diagram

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
            Worker->>Worker: Cache Lookup & Phreeqc Run
            Worker-->>Loop: WorkDispatcher::recvResults()
            
            Loop->>Loop: notify(POST_CHEMISTRY) [AI Training]
            Loop->>State: syncChemistryToTransport()
            Loop->>Loop: notify(ITERATION_END) [Output Snapshot]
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
- **Header**: [`src/Core/SimulationState.hpp`](file:///home/max/repo/poet/src/Core/SimulationState.hpp)
- **Source**: [`src/Core/SimulationState.cpp`](file:///home/max/repo/poet/src/Core/SimulationState.cpp)

Previously, `DiffusionModule` and `ChemistryModule` directly updated each other's internal `Field` references, causing tight cyclic coupling. `SimulationState` resolves this by acting as the single source of truth:
- Encapsulates `transport_field_` and `chemistry_field_`.
- Enforces explicit dimension parity checks during initialization.
- Provides directional, validated synchronization:
  - `syncTransportToChemistry()`: Transfers conserved transported species into the reactive chemistry field.
  - `syncChemistryToTransport()`: Writes updated reactive concentrations back into the physical transport grid.
  - `updateSpecies(species, source)`: Selectively overwrites specific columns (e.g. valid predictions from surrogate models).

### 4.2 Simulation Loop & Extensible Hooks
- **Headers**: [`src/Core/SimulationLoop.hpp`](file:///home/max/repo/poet/src/Core/SimulationLoop.hpp), [`src/Core/ISimulationHook.hpp`](file:///home/max/repo/poet/src/Core/ISimulationHook.hpp)
- **Source**: [`src/Core/SimulationLoop.cpp`](file:///home/max/repo/poet/src/Core/SimulationLoop.cpp)

`SimulationLoop` decouples iteration mechanics from physics and I/O. The simulation progress fires events defined in `SimulationEvent`:
- `SIMULATION_START`: Fired once before the first iteration.
- `ITERATION_START`: Fired at the beginning of each timestep.
- `PRE_TRANSPORT` / `POST_TRANSPORT`: Bracket the physical diffusion/advection solve.
- `PRE_CHEMISTRY` / `POST_CHEMISTRY`: Bracket the geochemical equilibrium calculation.
- `ITERATION_END`: Fired after both physics and chemistry are completed and states synchronized.
- `SIMULATION_END`: Fired after the final iteration.

Hooks receive an `IterationContext` containing:
- `iteration`: Current 1-based iteration index.
- `max_iterations`: Total number of scheduled timesteps.
- `dt`: Time step size for the current iteration (seconds).
- `current_time`: Accumulated simulation time (seconds).

### 4.3 Distributed Scheduling: `WorkDispatcher`
- **Header**: [`src/Chemistry/WorkDispatcher.hpp`](file:///home/max/repo/poet/src/Chemistry/WorkDispatcher.hpp)
- **Source**: [`src/Chemistry/WorkDispatcher.cpp`](file:///home/max/repo/poet/src/Chemistry/WorkDispatcher.cpp)

To scale geochemistry across multi-node clusters, `WorkDispatcher` manages MPI work distribution:
- **Dynamic Partitioning**: `calculatePackageSizes(total_cells, wp_size)` slices the grid into chunks.
- **Spatial Interleaving / Shuffling**: `shuffleField` and `unshuffleField` reorder contiguous spatial cells into interleaved packages. This disperses spatially clustered reactions across different workers, balancing compute load and avoiding hot spots in the Distributed Hash Table (DHT).
- **Buffer Serialization**: `packBuffer` and `unpackBuffer` pack cell values alongside metadata (package size, iteration, `dt`, current simulation time, global start index) into contiguous `std::vector<double>` transfer buffers with bit-exact precision.

### 4.4 Surrogate Acceleration: `IChemistryCache` & `AiSurrogateHook`
- **Headers**: [`src/Chemistry/Surrogates/IChemistryCache.hpp`](file:///home/max/repo/poet/src/Chemistry/Surrogates/IChemistryCache.hpp), [`src/Chemistry/Surrogates/AiSurrogateHook.hpp`](file:///home/max/repo/poet/src/Chemistry/Surrogates/AiSurrogateHook.hpp)
- **Source**: [`src/Chemistry/Surrogates/AiSurrogateHook.cpp`](file:///home/max/repo/poet/src/Chemistry/Surrogates/AiSurrogateHook.cpp)

POET employs multiple tiers of surrogate acceleration:
1. **Worker-Level Caching (`IChemistryCache`)**:
   - Generic contract: `lookup(key, result)`, `store(key, result)`, `clear()`, `getStats()`.
   - Implemented by DHT (exact match within scientific rounding tolerance) and PHT (locally linear interpolation).
2. **Master-Level AI Surrogates (`AiSurrogateHook`)**:
   - Decoupled from the engine core through `ISimulationHook`.
   - On `PRE_CHEMISTRY`: Runs batch inference and validation, marking accepted cells so workers skip full geochemical calculation.
   - On `POST_CHEMISTRY`: Collects newly computed equilibria as ground-truth training targets for online learning.

### 4.5 Configuration & I/O Abstraction
- **Headers**: [`src/IO/SimulationConfig.hpp`](file:///home/max/repo/poet/src/IO/SimulationConfig.hpp), [`src/IO/IConfigLoader.hpp`](file:///home/max/repo/poet/src/IO/IConfigLoader.hpp), [`src/IO/IOutputSink.hpp`](file:///home/max/repo/poet/src/IO/IOutputSink.hpp)

Provides pure C++ interfaces for configuration and output:
- `SimulationConfig`: Native domain model with comprehensive validation (`validate()`).
- `IConfigLoader`: Abstract source loader (supporting `.qs2`, `.rds`, `.R`, and future YAML/HDF5 formats).
- `IOutputSink`: Abstract destination sink (supporting R objects, CSV, HDF5, and `NullOutputSink` for headless benchmarking).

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

All unit and module tests are implemented using **Google Test** in the [`test/`](file:///home/max/repo/poet/test) directory.

### Running Tests
Execute the automated test suite via Ninja:
```bash
ninja -C build check
```

### Running Specific Test Suites
Filter tests by name using the standard Google Test filter flag:
```bash
./build/test/testPOET --gtest_filter="SimulationStateTest.*"
./build/test/testPOET --gtest_filter="WorkDispatcherTest.*"
./build/test/testPOET --gtest_filter="SimulationLoopTest.*"
./build/test/testPOET --gtest_filter="CommandLineParserTest.*"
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
