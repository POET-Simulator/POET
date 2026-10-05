#ifndef POET_CHEMISTRY_WORKER_HPP_
#define POET_CHEMISTRY_WORKER_HPP_

#include "ChemistryDefs.hpp"
#include "WorkDispatcher.hpp"

#include <cstdint>
#include <mpi.h>
#include <vector>

namespace poet {

/**
 * @brief Performance and idle timing statistics on a worker node.
 */
struct WorkerTimings {
  double phreeqc_t{0.0};
  double dht_get{0.0};
  double dht_fill{0.0};
  double idle_t{0.0};
  double interp_write_t{0.0};
  double interp_read_t{0.0};
  double interp_gather_t{0.0};
  double interp_fcall_t{0.0};
  uint32_t interp_calls{0};
  uint32_t dht_hits{0};
  uint32_t dht_evictions{0};
  uint32_t pht_hits{0};
};

/**
 * @brief Standalone worker execution unit for chemical reactions on non-master MPI ranks.
 */
class ChemistryWorker {
public:
  explicit ChemistryWorker(MPI_Comm comm = MPI_COMM_WORLD);
  virtual ~ChemistryWorker() = default;

  void setPropertyCount(uint32_t prop_count) { prop_count_ = prop_count; }
  uint32_t getPropertyCount() const { return prop_count_; }

  void setCellCount(uint32_t n_cells) { n_cells_ = n_cells; }
  uint32_t getCellCount() const { return n_cells_; }

  void setAiValidityVector(const std::vector<int> &validity) {
    ai_validity_ = validity;
  }
  const std::vector<int> &getAiValidityVector() const { return ai_validity_; }

  const WorkerTimings &getTimings() const { return timings_; }
  WorkerTimings &getTimings() { return timings_; }

  MPI_Comm getCommunicator() const { return comm_; }

private:
  MPI_Comm comm_;
  uint32_t prop_count_{0};
  uint32_t n_cells_{0};
  std::vector<int> ai_validity_;
  WorkerTimings timings_;
};

} // namespace poet

#endif // POET_CHEMISTRY_WORKER_HPP_
