#ifndef POET_CHEMISTRY_ICHEMISTRY_CACHE_HPP_
#define POET_CHEMISTRY_ICHEMISTRY_CACHE_HPP_

#include "Chemistry/ChemistryDefs.hpp"

#include <cstdint>
#include <vector>

namespace poet {

/**
 * @brief Output result from a chemistry cache lookup or computation.
 */
struct ChemistryResult {
  std::vector<double> concentrations;
  uint8_t source{CHEM_DHT};
};

/**
 * @brief Cache metrics and statistics.
 */
struct CacheStats {
  uint64_t hits{0};
  uint64_t misses{0};
  uint64_t evictions{0};

  double hit_rate() const {
    uint64_t total = hits + misses;
    return total > 0 ? static_cast<double>(hits) / static_cast<double>(total)
                     : 0.0;
  }
};

/**
 * @brief Abstract interface for chemical surrogate caches (DHT, PHT, etc.).
 */
class IChemistryCache {
public:
  virtual ~IChemistryCache() = default;

  /**
   * @brief Lookup chemical equilibrium in cache for a given key.
   *
   * @param input_key Vector of input species concentrations
   * @param result Output structure populated if lookup succeeds
   * @return true on cache hit, false on cache miss
   */
  virtual bool lookup(const std::vector<double> &input_key,
                      ChemistryResult &result) = 0;

  /**
   * @brief Store a computed chemical equilibrium into the cache.
   *
   * @param input_key Vector of input species concentrations
   * @param result Computed equilibrium concentrations
   */
  virtual void store(const std::vector<double> &input_key,
                     const ChemistryResult &result) = 0;

  /**
   * @brief Clear all entries and reset stats.
   */
  virtual void clear() = 0;

  /**
   * @brief Retrieve accumulated cache performance statistics.
   */
  virtual CacheStats getStats() const = 0;
};

} // namespace poet

#endif // POET_CHEMISTRY_ICHEMISTRY_CACHE_HPP_
