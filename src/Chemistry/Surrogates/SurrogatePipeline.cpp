#include "SurrogatePipeline.hpp"

namespace poet {

SurrogatePipeline::SurrogatePipeline(std::shared_ptr<DhtCache> l1_exact_cache,
                                     std::shared_ptr<PhtCache> l2_approx_cache,
                                     std::shared_ptr<IChemistryCache> l2_generic_cache,
                                     bool exact_matching_enabled)
    : l1_exact_(std::move(l1_exact_cache)),
      l2_pht_(std::move(l2_approx_cache)),
      l2_generic_(std::move(l2_generic_cache)),
      exact_matching_enabled_(exact_matching_enabled) {}

bool SurrogatePipeline::lookup(const std::vector<double> &input_key,
                               ChemistryResult &result) {
  if (l1_exact_ && exact_matching_enabled_ &&
      l1_exact_->lookup(input_key, result)) {
    pipeline_stats_.hits++;
    return true;
  }

  if (l2_pht_ && l2_pht_->lookup(input_key, result)) {
    pipeline_stats_.hits++;
    return true;
  }

  if (l2_generic_ && l2_generic_->lookup(input_key, result)) {
    pipeline_stats_.hits++;
    return true;
  }

  pipeline_stats_.misses++;
  return false;
}

void SurrogatePipeline::store(const std::vector<double> &input_key,
                              const ChemistryResult &result) {
  if (l1_exact_) {
    l1_exact_->store(input_key, result);
  }
  if (l2_pht_) {
    l2_pht_->store(input_key, result);
  }
  if (l2_generic_) {
    l2_generic_->store(input_key, result);
  }
}

void SurrogatePipeline::clear() {
  if (l1_exact_) {
    l1_exact_->clear();
  }
  if (l2_pht_) {
    l2_pht_->clear();
  }
  if (l2_generic_) {
    l2_generic_->clear();
  }
  pipeline_stats_ = CacheStats{};
}

CacheStats SurrogatePipeline::getStats() const {
  CacheStats aggregated = pipeline_stats_;
  if (l1_exact_) {
    auto s1 = l1_exact_->getStats();
    aggregated.hits += s1.hits;
    aggregated.misses += s1.misses;
    aggregated.evictions += s1.evictions;
  }
  if (l2_pht_) {
    auto s2 = l2_pht_->getStats();
    aggregated.hits += s2.hits;
    aggregated.misses += s2.misses;
    aggregated.evictions += s2.evictions;
  }
  if (l2_generic_) {
    auto s3 = l2_generic_->getStats();
    aggregated.hits += s3.hits;
    aggregated.misses += s3.misses;
    aggregated.evictions += s3.evictions;
  }
  return aggregated;
}

void SurrogatePipeline::evaluatePackage(WorkPackage &wp, double dt) {
  if (l1_exact_) {
    if (exact_matching_enabled_) {
      l1_exact_->checkWorkPackage(wp, dt);
    } else {
      l1_exact_->prepareKeys(wp, dt);
    }
  }

  if (l2_pht_) {
    if (l1_exact_) {
      l2_pht_->evaluateWorkPackage(wp, l1_exact_->getLastKeys());
    } else {
      std::vector<LookupKey> fine_keys;
      l2_pht_->evaluateWorkPackage(wp, fine_keys);
    }
  }

  if (l2_generic_) {
    for (std::size_t i = 0; i < wp.size; ++i) {
      if (wp.mapping[i] == CHEM_PQC) {
        ChemistryResult res;
        if (l2_generic_->lookup(wp.input[i], res)) {
          wp.output[i] = std::move(res.concentrations);
          wp.mapping[i] = res.source;
        }
      }
    }
  }
}

void SurrogatePipeline::commitPackage(const WorkPackage &wp, double dt) {
  if (l1_exact_) {
    l1_exact_->fillFromWorkPackage(wp, dt);

    if (l2_pht_) {
      const auto &keys = l1_exact_->getLastKeys();
      const auto &locations = l1_exact_->getLastLocations();
      const auto &mask = l1_exact_->getLastFilledMask();

      for (std::size_t i = 0; i < mask.size(); ++i) {
        if (mask[i]) {
          l2_pht_->writeLocation(keys[i], locations[i]);
        }
      }
    }
  }

  if (l2_generic_) {
    for (std::size_t i = 0; i < wp.size; ++i) {
      if (wp.mapping[i] == CHEM_PQC) {
        ChemistryResult res;
        res.concentrations = wp.output[i];
        res.source = CHEM_PQC;
        l2_generic_->store(wp.input[i], res);
      }
    }
  }
}

} // namespace poet
