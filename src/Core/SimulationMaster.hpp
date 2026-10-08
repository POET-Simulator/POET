#ifndef POET_CORE_SIMULATION_MASTER_HPP_
#define POET_CORE_SIMULATION_MASTER_HPP_

#include <poet.hpp>

#include <memory>
#include <mpi.h>

namespace poet {

/**
 * @class SimulationMaster
 * @brief Master-side orchestrator (Rank 0) managing simulation lifecycle,
 * coupled modules, lifecycle hooks, and profiling output.
 *
 * SimulationMaster encapsulates the entire execution flow on the MPI root node.
 * It coordinates:
 * - Domain grid and species initialization via InitialList.
 * - Instantiation of physical transport (DiffusionModule) and geochemical reactions (ChemistryModule).
 * - Central state encapsulation through SimulationState.
 * - Iteration progression using SimulationLoop.
 * - Hook notifications for AI surrogate inference/training and periodic snapshot exports.
 * - Profiling data collection and persistent storage via RInside/SaveRObj.
 */
class SimulationMaster {
public:
  /**
   * @brief Construct a new SimulationMaster coordinator.
   * @param comm The MPI communicator (defaults to MPI_COMM_WORLD).
   */
  explicit SimulationMaster(MPI_Comm comm = MPI_COMM_WORLD);

  /**
   * @brief Destructor. Cleans up internal state and PIMPL resources.
   */
  ~SimulationMaster();

  /**
   * @brief Initialize master state, transport, chemistry, and lifecycle hooks.
   *
   * Imports initial grids and parameter lists from R, broadcasts species metadata
   * to worker nodes, initializes physical transport and chemistry modules, and registers
   * standard hooks (AI surrogate and snapshot output).
   *
   * @param params Validated simulation runtime parameters.
   * @throws std::runtime_error If R script parsing or module initialization fails.
   */
  void initialize(const RuntimeParameters &params);

  /**
   * @brief Execute the coupled reactive transport simulation loop.
   *
   * Iterates through scheduled timesteps, orchestrating the operator splitting between
   * physical diffusion/advection and geochemical reaction calculations, notifying
   * lifecycle hooks at each phase.
   */
  void run();

  /**
   * @brief Finalize simulation, instruct workers to terminate, and export metrics.
   *
   * Collects distributed performance metrics from workers (Phreeqc runtimes, DHT hits/evictions,
   * interpolation stats), stops worker listening loops via MasterLoopBreak, and writes
   * final timings to disk.
   */
  void finalize();

private:
  MPI_Comm comm_;
  RuntimeParameters params_;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace poet

#endif // POET_CORE_SIMULATION_MASTER_HPP_
