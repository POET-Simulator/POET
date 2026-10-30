#ifndef POET_SURROGATES_DHT_CACHE_HPP_
#define POET_SURROGATES_DHT_CACHE_HPP_

/**
 * @file DhtCache.hpp
 * @brief Distributed Hash Table (DHT) exact-match surrogate cache.
 * @author POET Development Team
 * @date 2026
 */

#include "Chemistry/ChemistryDefs.hpp"
#include "Chemistry/Surrogates/IChemistryCache.hpp"
#include "Chemistry/Surrogates/Keys/KeyBuilder.hpp"
#include "Chemistry/Surrogates/Keys/LookupKey.hpp"
#include "Chemistry/Surrogates/Transformations/RateTransformer.hpp"
#include "Init/InitialList.hpp"

#include <memory>
#include <mpi.h>
#include <string>
#include <utility>
#include <vector>

extern "C" {
#include "Chemistry/Surrogates/DHT/DHT.h"
}

namespace poet {

using DHT_Location = std::pair<std::uint32_t, std::uint32_t>;

/**
 * @class DhtCache
 * @brief Thread-safe distributed hash table implementing IChemistryCache.
 *
 * Wraps MPI One-Sided (RMA) distributed hash table storage. Provides both
 * fine-grained key/value lookups (IChemistryCache) and vectorized batch operations
 * on WorkPackage structures.
 */
class DhtCache : public IChemistryCache {
public:
  /**
   * @brief Construct a new DhtCache instance.
   *
   * @param comm Dedicated MPI communicator for the worker DHT group.
   * @param size_bytes Total table memory allocated per worker process.
   * @param key_builder Helper for significant digit key formatting.
   * @param rate_transformer Converter for rate delta storage layouts.
   * @param data_count Total number of output chemical components.
   * @param output_names Chemical component names.
   * @param hooks Simulation hook functions (e.g. dht_fill).
   */
  DhtCache(MPI_Comm comm,
           uint64_t size_bytes,
           KeyBuilder key_builder,
           RateTransformer rate_transformer,
           uint32_t data_count,
           std::vector<std::string> output_names = {},
           InitialList::ChemistryHookFunctions hooks = {});

  /**
   * @brief Destructor. Destroys MPI RMA windows and frees table memory.
   */
  ~DhtCache() override;

  /**
   * @brief Lookup chemical equilibrium in DHT for a single cell concentration vector.
   */
  bool lookup(const std::vector<double> &input_key,
              ChemistryResult &result) override;

  /**
   * @brief Store computed chemical equilibrium into DHT for a single cell.
   */
  void store(const std::vector<double> &input_key,
             const ChemistryResult &result) override;

  /**
   * @brief Clear all table entries and reset hit/miss counters.
   */
  void clear() override;

  /**
   * @brief Retrieve accumulated cache performance statistics.
   */
  CacheStats getStats() const override;

  /**
   * @brief Reset hit, miss, and eviction counters.
   */
  void resetCounter();

  /**
   * @brief Retrieve hit counter.
   */
  uint64_t getHits() const;

  /**
   * @brief Retrieve eviction counter.
   */
  uint64_t getEvictions() const;

  /**
   * @brief Precompute lookup keys for all cells in a WorkPackage.
   *
   * @param wp Work package containing input chemistry cells.
   * @param dt Current simulation timestep size in seconds.
   */
  void prepareKeys(const WorkPackage &wp, double dt);

  /**
   * @brief Vectorized lookup for an entire WorkPackage.
   *
   * Checks DHT for each cell; if found, populates work_package.output[i]
   * and marks work_package.mapping[i] = CHEM_DHT.
   *
   * @param wp Work package to query and mutate in-place.
   * @param dt Current simulation timestep size in seconds.
   */
  void checkWorkPackage(WorkPackage &wp, double dt);

  /**
   * @brief Vectorized insertion of newly computed equilibria from a WorkPackage.
   *
   * Inserts cells where mapping[i] == CHEM_PQC into the DHT.
   *
   * @param wp Work package containing simulated input and output values.
   * @param dt Current simulation timestep size in seconds.
   */
  void fillFromWorkPackage(const WorkPackage &wp, double dt);

  /**
   * @brief Export DHT snapshot to file.
   * @param filename Path to snapshot file.
   * @return int 0 on success, non-zero on failure.
   */
  int tableToFile(const std::string &filename);

  /**
   * @brief Import DHT snapshot from file.
   * @param filename Path to snapshot file.
   * @return int 0 on success, non-zero on failure.
   */
  int fileToTable(const std::string &filename);

  /**
   * @brief Print table statistics to standard output.
   */
  void writeStats();

  /**
   * @brief Access the worker communicator.
   */
  MPI_Comm getCommunicator() const;

  /**
   * @brief Access the raw internal C DHT pointer.
   */
  DHT *getDHTObject() const;

  /**
   * @brief Access the raw internal C DHT pointer (for legacy void* interop).
   */
  void *getRawDhtObject() const;

  /**
   * @brief Access the internal KeyBuilder.
   */
  const KeyBuilder &getKeyBuilder() const;

  /**
   * @brief Access the internal RateTransformer.
   */
  const RateTransformer &getRateTransformer() const;

  /**
   * @brief Access fine keys evaluated during the last WorkPackage check.
   */
  const std::vector<LookupKey> &getLastKeys() const;

  /**
   * @brief Access memory locations of newly written items from the last fill.
   */
  const std::vector<DHT_Location> &getLastLocations() const;

  /**
   * @brief Access mask of whether each cell was successfully written in the last fill.
   */
  const std::vector<bool> &getLastFilledMask() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace poet

#endif // POET_SURROGATES_DHT_CACHE_HPP_
