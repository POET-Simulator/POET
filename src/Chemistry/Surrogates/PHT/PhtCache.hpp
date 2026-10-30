#ifndef POET_SURROGATES_PHT_CACHE_HPP_
#define POET_SURROGATES_PHT_CACHE_HPP_

/**
 * @file PhtCache.hpp
 * @brief Proximity Hash Table approximation cache implementing IChemistryCache.
 * @author POET Development Team
 * @date 2026
 */

#include "Chemistry/ChemistryDefs.hpp"
#include "Chemistry/Surrogates/IChemistryCache.hpp"
#include "Chemistry/Surrogates/Keys/LookupKey.hpp"
#include "Chemistry/Surrogates/PHT/ProximityHashTable.hpp"
#include "DataStructures/NamedVector.hpp"
#include "Init/InitialList.hpp"

#include <memory>
#include <string>
#include <vector>

namespace poet {

/**
 * @class PhtCache
 * @brief Tier-2 surrogate cache providing spatial approximation via PHT gathering and IDW interpolation.
 */
class PhtCache : public IChemistryCache {
public:
  static constexpr std::uint32_t COARSE_DIFF = 2;

  /**
   * @brief Construct a new PhtCache.
   *
   * @param entries_per_bucket Maximum candidate entries per spatial bucket.
   * @param size_bytes Total PHT memory capacity across processes.
   * @param min_entries_needed Minimum gathering points required to attempt interpolation.
   * @param source_dht Underlying DHT instance for RMA data gathering.
   * @param coarse_signifs Significant digits for coarse spatial hashing.
   * @param pht_key_indices Index mapping of PHT coarse keys into the fine key vector.
   * @param dht_key_indices Index mapping of DHT input key species into the field vector.
   * @param prop_names Names of chemical properties.
   * @param hooks Chemistry simulation hooks (e.g., R interp_pre / interp_post).
   * @param comm MPI communicator.
   */
  PhtCache(std::uint32_t entries_per_bucket, std::uint64_t size_bytes,
           std::uint32_t min_entries_needed, DHT *source_dht,
           const NamedVector<std::uint32_t> &coarse_signifs,
           const std::vector<std::int32_t> &pht_key_indices,
           const std::vector<std::int32_t> &dht_key_indices,
           const std::vector<std::string> &prop_names,
           const InitialList::ChemistryHookFunctions &hooks,
           MPI_Comm comm);

  ~PhtCache() override;

  bool lookup(const std::vector<double> &input_key,
              ChemistryResult &result) override;

  void store(const std::vector<double> &input_key,
             const ChemistryResult &result) override;

  void clear() override;

  CacheStats getStats() const override;

  /**
   * @brief Evaluate WorkPackage cells via interpolation.
   *
   * @param wp WorkPackage to evaluate in-place.
   * @param fine_keys Precomputed fine keys from KeyBuilder.
   */
  void evaluateWorkPackage(WorkPackage &wp, const std::vector<LookupKey> &fine_keys);

  /**
   * @brief Commit a written DHT entry location into the coarse PHT index.
   *
   * @param fine_key Fine key of the newly computed equilibrium.
   * @param location Target DHT memory location (rank, index).
   */
  void writeLocation(const LookupKey &fine_key, DHT_Location location);

  /**
   * @brief Build coarse key from fine key.
   */
  LookupKey roundKey(const LookupKey &fine_key) const;

  double getPHTWriteTime() const;
  double getPHTReadTime() const;
  double getDHTGatherTime() const;
  double getInterpolationTime() const;
  std::uint32_t getInterpolationCount() const;
  std::vector<std::uint32_t> getLocalCacheHits() const;
  void resetCounter();

  DHT *getDHTObject();

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace poet

#endif // POET_SURROGATES_PHT_CACHE_HPP_

