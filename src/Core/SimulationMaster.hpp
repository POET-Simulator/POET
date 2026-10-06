#ifndef POET_CORE_SIMULATION_MASTER_HPP_
#define POET_CORE_SIMULATION_MASTER_HPP_

#include <poet.hpp>

#include <memory>
#include <mpi.h>

namespace poet {

/**
 * @brief Master-side orchestrator (Rank 0) managing simulation lifecycle,
 * coupled modules, lifecycle hooks, and profiling output.
 */
class SimulationMaster {
public:
  explicit SimulationMaster(MPI_Comm comm = MPI_COMM_WORLD);
  ~SimulationMaster();

  /**
   * @brief Initialize master state, transport, chemistry, and hooks.
   */
  void initialize(const RuntimeParameters &params);

  /**
   * @brief Run the coupled simulation loop.
   */
  void run();

  /**
   * @brief Finalize simulation, stop workers, and export performance metrics.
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
