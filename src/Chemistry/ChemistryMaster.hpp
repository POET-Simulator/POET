#ifndef POET_CHEMISTRY_MASTER_HPP_
#define POET_CHEMISTRY_MASTER_HPP_

/**
 * @file ChemistryMaster.hpp
 * @brief Master-side orchestrator for distributed geochemical simulation.
 * @author POET Development Team
 * @date 2026
 */

#include "ChemistryDefs.hpp"
#include "DataStructures/Field.hpp"
#include "Init/InitialList.hpp"

#include <cstdint>
#include <memory>
#include <mpi.h>
#include <string>
#include <vector>

namespace poet {

/**
 * @class ChemistryMaster
 * @brief Master-side orchestrator (Rank 0) for chemical reaction phases.
 *
 * ChemistryMaster owns the master-side chemical domain field, delegates
 * work package scheduling across distributed worker ranks to WorkDispatcher,
 * coordinates MPI control broadcasts with worker processes, and aggregates
 * worker runtime performance statistics and surrogate cache metrics.
 */
class ChemistryMaster {
public:
  /**
   * @brief Construct a new ChemistryMaster instance.
   *
   * @param wp_size Target number of grid cells per work package.
   * @param chem_params Chemical initialization parameters from input script.
   * @param communicator MPI communicator (defaults to MPI_COMM_WORLD).
   */
  ChemistryMaster(uint32_t wp_size,
                  const InitialList::ChemistryInit &chem_params,
                  MPI_Comm communicator = MPI_COMM_WORLD);

  /**
   * @brief Destructor. Cleans up internal master resources.
   */
  ~ChemistryMaster();

  /**
   * @brief Set the domain chemical field and broadcast property metadata.
   *
   * Stores the initial domain chemistry field on Rank 0 and broadcasts the
   * CHEM_FIELD_INIT control tag along with the property count to all worker ranks.
   *
   * @param field The full domain chemical Field.
   */
  void masterSetField(Field field);

  /**
   * @brief Configure surrogate parameters and initialize master-side surrogate state.
   *
   * Participates in surrogate setup broadcasts, configures DHT and PHT
   * parameters, and manages the master communicator split for worker DHT groups.
   *
   * @param setup Validated surrogate configuration parameters.
   */
  void masterEnableSurrogates(const SurrogateSetup &setup);

  /**
   * @brief Execute chemical reactions for the current timestep dt.
   *
   * Broadcasts the work loop command to worker processes, dispatches interleaved
   * cell packages across available workers via WorkDispatcher, and collects the
   * updated chemical equilibrium state.
   *
   * @param dt Current time step size in seconds.
   */
  void simulate(double dt);

  /**
   * @brief Retrieve a mutable reference to the chemical domain field.
   * @return Field& Reference to the master-side chemical field.
   */
  Field &getField();

  /**
   * @brief Retrieve a const reference to the chemical domain field.
   * @return const Field& Const reference to the master-side chemical field.
   */
  const Field &getField() const;

  /**
   * @brief Enable or disable visual ASCII progress bar during dispatch.
   * @param enabled True to print progress bar to stdout, false otherwise.
   */
  void setProgressBarPrintout(bool enabled);

  /**
   * @brief Set the AI surrogate validation mask received from R.
   *
   * Specifies which cells have valid AI surrogate predictions and do not
   * require full geochemical equilibrium solves on the worker nodes.
   *
   * @param r_vector Binary indicator vector (1 = valid prediction, 0 = evaluate via Phreeqc).
   */
  void set_ai_surrogate_validity_vector(std::vector<int> r_vector);

  /**
   * @brief Broadcast termination signal to all worker processes.
   *
   * Broadcasts the CHEM_BREAK_MAIN_LOOP tag to advise all worker event loops
   * to exit and perform post-simulation cleanup.
   */
  void MasterLoopBreak();

  /**
   * @brief Get the accumulated master wall-clock time spent in chemistry phases.
   * @return Total chemistry simulation time in seconds.
   */
  double GetChemistryTime() const;

  /**
   * @brief Get the accumulated idle time spent waiting for worker responses.
   * @return Total idle wait time in seconds.
   */
  double GetMasterIdleTime() const;

  /**
   * @brief Get the accumulated sequential time spent in field shuffling/unshuffling.
   * @return Total sequential preprocessing time in seconds.
   */
  double GetMasterSequentialTime() const;

  /**
   * @brief Get the accumulated time spent in the master send/receive loop.
   * @return Total loop communication time in seconds.
   */
  double GetMasterLoopTime() const;

  /**
   * @brief Collect accumulated Phreeqc compute timings from all worker ranks.
   * @return std::vector<double> Vector of Phreeqc runtimes per worker.
   */
  std::vector<double> GetWorkerPhreeqcTimings() const;

  /**
   * @brief Collect accumulated DHT cache query timings from all worker ranks.
   * @return std::vector<double> Vector of DHT lookup durations per worker.
   */
  std::vector<double> GetWorkerDHTGetTimings() const;

  /**
   * @brief Collect accumulated DHT insertion timings from all worker ranks.
   * @return std::vector<double> Vector of DHT write durations per worker.
   */
  std::vector<double> GetWorkerDHTFillTimings() const;

  /**
   * @brief Collect accumulated idle wait timings from all worker ranks.
   * @return std::vector<double> Vector of idle durations per worker.
   */
  std::vector<double> GetWorkerIdleTimings() const;

  /**
   * @brief Collect total DHT cache hits aggregated across all worker ranks.
   * @return std::vector<uint32_t> Vector of DHT hit counts per worker.
   */
  std::vector<uint32_t> GetWorkerDHTHits() const;

  /**
   * @brief Collect total DHT hash bucket evictions from all worker ranks.
   * @return std::vector<uint32_t> Vector of eviction counts per worker.
   */
  std::vector<uint32_t> GetWorkerDHTEvictions() const;

  /**
   * @brief Collect total PHT interpolation function calls across all workers.
   * @return std::vector<uint32_t> Vector of interpolation call counts per worker.
   */
  std::vector<uint32_t> GetWorkerInterpolationCalls() const;

  /**
   * @brief Collect PHT interpolation table write timings from all workers.
   * @return std::vector<double> Vector of write durations per worker.
   */
  std::vector<double> GetWorkerInterpolationWriteTimings() const;

  /**
   * @brief Collect PHT interpolation table read timings from all workers.
   * @return std::vector<double> Vector of read durations per worker.
   */
  std::vector<double> GetWorkerInterpolationReadTimings() const;

  /**
   * @brief Collect DHT neighbor gather timings for interpolation across workers.
   * @return std::vector<double> Vector of gather durations per worker.
   */
  std::vector<double> GetWorkerInterpolationGatherTimings() const;

  /**
   * @brief Collect mathematical interpolation evaluation timings across workers.
   * @return std::vector<double> Vector of interpolation function call durations per worker.
   */
  std::vector<double> GetWorkerInterpolationFunctionCallTimings() const;

  /**
   * @brief Collect PHT local cache hit metrics across all worker ranks.
   * @return std::vector<uint32_t> Vector of PHT cache hits per worker.
   */
  std::vector<uint32_t> GetWorkerPHTCacheHits() const;

private:
  MPI_Comm comm_;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace poet

#endif // POET_CHEMISTRY_MASTER_HPP_
