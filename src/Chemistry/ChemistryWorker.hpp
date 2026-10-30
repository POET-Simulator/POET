#ifndef POET_CHEMISTRY_WORKER_HPP_
#define POET_CHEMISTRY_WORKER_HPP_

/**
 * @file ChemistryWorker.hpp
 * @brief Distributed chemical worker execution engine.
 * @author POET Development Team
 * @date 2026
 */

#include "ChemistryDefs.hpp"
#include "Init/InitialList.hpp"

#include <cstdint>
#include <memory>
#include <mpi.h>
#include <string>
#include <vector>

namespace poet {

/**
 * @struct WorkerTimings
 * @brief Performance and idle timing statistics on a worker node.
 */
struct WorkerTimings {
  double phreeqc_t{0.0};       //!< Accumulated time spent in Phreeqc calculations (seconds)
  double dht_get{0.0};         //!< Accumulated time spent querying the DHT (seconds)
  double dht_fill{0.0};        //!< Accumulated time spent inserting results into the DHT (seconds)
  double idle_t{0.0};          //!< Accumulated idle wait time for work packages (seconds)
  double interp_write_t{0.0};  //!< Accumulated time writing to interpolation table (seconds)
  double interp_read_t{0.0};   //!< Accumulated time reading from interpolation table (seconds)
  double interp_gather_t{0.0}; //!< Accumulated time gathering DHT points for interpolation (seconds)
  double interp_fcall_t{0.0};  //!< Accumulated time executing interpolation function (seconds)
  uint32_t interp_calls{0};    //!< Count of successful interpolation evaluations
  uint32_t dht_hits{0};        //!< Count of exact DHT cache hits
  uint32_t dht_evictions{0};   //!< Count of DHT entry evictions due to table saturation
  uint32_t pht_hits{0};        //!< Count of Proximity Hash Table (PHT) cache hits
};

/**
 * @class ChemistryWorker
 * @brief Standalone worker execution unit for chemical reactions on non-master MPI ranks.
 *
 * ChemistryWorker encapsulates execution on distributed compute nodes (Rank > 0).
 * It listens on an MPI message loop, receives work packages serialized by WorkDispatcher,
 * checks surrogate caches (DHT and PHT interpolation), delegates un-cached cells
 * to local Phreeqc instances, and returns results to the master rank.
 */
class ChemistryWorker {
public:
  /**
   * @brief Construct a new ChemistryWorker instance.
   * @param comm The MPI communicator (defaults to MPI_COMM_WORLD).
   */
  explicit ChemistryWorker(MPI_Comm comm = MPI_COMM_WORLD);

  /**
   * @brief Destructor. Releases local surrogate tables and Phreeqc instances.
   */
  virtual ~ChemistryWorker();

  /**
   * @brief Initialize local Phreeqc instance and load geochemical databases.
   *
   * Instantiates PhreeqcRunner with the subset of solution IDs assigned to this
   * worker from the user-provided Phreeqc script.
   *
   * @param chem_params Chemistry initialization parameters from input script.
   */
  void initialize(const InitialList::ChemistryInit &chem_params);

  /**
   * @brief Configure and allocate surrogate caches (DHT and Interpolation).
   *
   * Splits the MPI communicator into a dedicated worker group, allocates the
   * shared Distributed Hash Table, and configures interpolation parameters.
   *
   * @param setup Validated surrogate configuration parameters.
   */
  void setupSurrogates(const SurrogateSetup &setup);

  /**
   * @brief Enter the worker event loop listening for master control commands.
   *
   * Blocks in a command probe loop responding to broadcast tags:
   * - CHEM_FIELD_INIT: Configures property dimensions.
   * - CHEM_AI_BCAST_VALIDITY: Receives AI surrogate validity masks.
   * - CHEM_WORK_LOOP: Processes incoming work packages (LOOP_WORK) until LOOP_END.
   * - CHEM_PERF: Transmits local timings and cache hit metrics to the master.
   * - CHEM_BREAK_MAIN_LOOP: Performs post-simulation disk dumps and exits cleanly.
   */
  void runLoop();

  /**
   * @brief Set the count of transported chemical species / properties per cell.
   * @param prop_count Number of chemical components.
   */
  void setPropertyCount(uint32_t prop_count);

  /**
   * @brief Get the count of chemical species / properties per cell.
   * @return uint32_t Number of properties.
   */
  uint32_t getPropertyCount() const;

  /**
   * @brief Set the total number of cells in the spatial domain.
   * @param n_cells Total cell count.
   */
  void setCellCount(uint32_t n_cells);

  /**
   * @brief Get the total number of cells in the spatial domain.
   * @return uint32_t Total cell count.
   */
  uint32_t getCellCount() const;

  /**
   * @brief Set the AI surrogate prediction validity mask.
   * @param validity Binary indicator vector (1 = valid, 0 = invalid).
   */
  void setAiValidityVector(const std::vector<int> &validity);

  /**
   * @brief Get the current AI surrogate validity mask.
   * @return const std::vector<int>& Reference to validity mask.
   */
  const std::vector<int> &getAiValidityVector() const;

  /**
   * @brief Retrieve const reference to accumulated worker timings.
   * @return const WorkerTimings& Worker performance metrics.
   */
  const WorkerTimings &getTimings() const;

  /**
   * @brief Retrieve mutable reference to accumulated worker timings.
   * @return WorkerTimings& Worker performance metrics.
   */
  WorkerTimings &getTimings();

  /**
   * @brief Get the MPI communicator used by this worker.
   * @return MPI_Comm The worker communicator.
   */
  MPI_Comm getCommunicator() const { return comm_; }

private:
  MPI_Comm comm_;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace poet

#endif // POET_CHEMISTRY_WORKER_HPP_
