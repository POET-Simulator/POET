#ifndef POET_CORE_SIMULATION_WORKER_HPP_
#define POET_CORE_SIMULATION_WORKER_HPP_

#include <poet.hpp>

#include <memory>
#include <mpi.h>

namespace poet {

/**
 * @brief Worker-side orchestrator (Rank > 0) processing distributed chemistry packages.
 */
class SimulationWorker {
public:
  explicit SimulationWorker(MPI_Comm comm = MPI_COMM_WORLD);
  ~SimulationWorker();

  /**
   * @brief Initialize worker modules and surrogates.
   */
  void initialize(const RuntimeParameters &params);

  /**
   * @brief Run the worker loop listening for MPI packages until termination.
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
