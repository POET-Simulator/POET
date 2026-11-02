#ifndef POET_CORE_SIMULATION_WORKER_HPP_
#define POET_CORE_SIMULATION_WORKER_HPP_

#include <poet.hpp>

#include <memory>
#include <mpi.h>

namespace poet {

/**
 * @class SimulationWorker
 * @brief Worker-side orchestrator (Rank > 0) processing distributed chemistry packages.
 *
 * SimulationWorker encapsulates execution on distributed compute nodes.
 * It is completely independent of master-side state (no transport grid knowledge,
 * no R file writing). Its responsibilities include:
 * - Receiving domain species names and baseline totals via MPI broadcast during initialization.
 * - Initializing local Phreeqc instances and surrogate caches (DHT, PHT).
 * - Entering an event loop waiting for work package messages (LOOP_WORK) from WorkDispatcher.
 * - Executing geochemical equilibrium reactions and caching results.
 * - Returning compute timings and surrogate cache statistics upon completion.
 */
class SimulationWorker {
public:
  /**
   * @brief Construct a new SimulationWorker instance.
   * @param comm The MPI communicator (defaults to MPI_COMM_WORLD).
   */
  explicit SimulationWorker(MPI_Comm comm = MPI_COMM_WORLD);

  /**
   * @brief Destructor. Cleans up internal worker resources.
   */
  ~SimulationWorker();

  /**
   * @brief Initialize worker modules, Phreeqc instances, and surrogate caches.
   *
   * Participates in initial MPI broadcasts from the master to configure species lists
   * and allocates memory for chemistry and surrogate data structures.
   *
   * @param params Validated simulation runtime parameters.
   */
  void initialize(const RuntimeParameters &params);

  /**
   * @brief Run the worker loop listening for MPI packages until termination.
   *
   * Blocks in a message probe loop, receiving chemical packages, performing
   * surrogate lookups or Phreeqc calculations, sending back results, and exiting
   * cleanly when CHEM_BREAK_MAIN_LOOP is signaled by the master.
   */
  void run();

private:
  MPI_Comm comm_;
  RuntimeParameters params_;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace poet

#endif // POET_CORE_SIMULATION_WORKER_HPP_
