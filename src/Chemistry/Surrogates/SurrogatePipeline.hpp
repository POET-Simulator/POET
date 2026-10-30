#ifndef POET_SURROGATES_SURROGATE_PIPELINE_HPP_
#define POET_SURROGATES_SURROGATE_PIPELINE_HPP_

/**
 * @file SurrogatePipeline.hpp
 * @brief Tiered surrogate pipeline orchestrating L1 exact match and L2 approximation caches.
 * @author POET Development Team
 * @date 2026
 */

#include "Chemistry/ChemistryDefs.hpp"
#include "Chemistry/Surrogates/DHT/DhtCache.hpp"
#include "Chemistry/Surrogates/IChemistryCache.hpp"
#include "Chemistry/Surrogates/PHT/PhtCache.hpp"

#include <memory>
#include <vector>

namespace poet {

/**
 * @class SurrogatePipeline
 * @brief Multi-tier cache orchestrator implementing IChemistryCache.
 *
 * Dispatches queries first to L1 (exact match DHT). If a miss occurs, delegates
 * to L2 (PHT interpolation). If both miss, leaves the cell marked for Phreeqc.
 */
class SurrogatePipeline : public IChemistryCache {
public:
  /**
   * @brief Construct a new SurrogatePipeline.
   *
   * @param l1_exact_cache Primary exact-match cache (DHT). Can be nullptr if disabled.
   * @param l2_approx_cache Secondary approximation cache (PHT). Can be nullptr if disabled.
   * @param l2_generic_cache Optional generic cache tier (e.g. for testing/mocking).
   * @param exact_matching_enabled Whether L1 exact matching lookup is actively queried.
   */
  SurrogatePipeline(std::shared_ptr<DhtCache> l1_exact_cache = nullptr,
                    std::shared_ptr<PhtCache> l2_approx_cache = nullptr,
                    std::shared_ptr<IChemistryCache> l2_generic_cache = nullptr,
                    bool exact_matching_enabled = true);

  ~SurrogatePipeline() override = default;

  bool lookup(const std::vector<double> &input_key,
              ChemistryResult &result) override;

  void store(const std::vector<double> &input_key,
             const ChemistryResult &result) override;

  void clear() override;

  CacheStats getStats() const override;

  /**
   * @brief Vectorized pipeline evaluation for a WorkPackage.
   */
  void evaluatePackage(WorkPackage &wp, double dt);

  /**
   * @brief Commit newly computed equilibria (mapping == CHEM_PQC) into the cache tiers.
   */
  void commitPackage(const WorkPackage &wp, double dt);

  /**
   * @brief Check whether any surrogate tier is active.
   */
  bool isEnabled() const {
    return (l1_exact_ != nullptr) || (l2_pht_ != nullptr) ||
           (l2_generic_ != nullptr);
  }

  /**
   * @brief Check whether L1 exact matching is active.
   */
  bool isExactMatchingEnabled() const { return exact_matching_enabled_; }

  /**
   * @brief Access L1 exact cache.
   */
  std::shared_ptr<DhtCache> getL1Cache() const { return l1_exact_; }

  /**
   * @brief Access L2 approximation cache.
   */
  std::shared_ptr<PhtCache> getL2Cache() const { return l2_pht_; }

private:
  std::shared_ptr<DhtCache> l1_exact_;
  std::shared_ptr<PhtCache> l2_pht_;
  std::shared_ptr<IChemistryCache> l2_generic_;
  bool exact_matching_enabled_{true};
  mutable CacheStats pipeline_stats_{};
};

} // namespace poet

#endif // POET_SURROGATES_SURROGATE_PIPELINE_HPP_
