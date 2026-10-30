#include "PhtCache.hpp"

#include "Chemistry/Surrogates/Interpolation/InterpolationEngine.hpp"
#include "Chemistry/Surrogates/Keys/Rounding.hpp"

#include <Rcpp.h>
#include <cmath>
#include <unordered_map>

namespace poet {

struct PhtCache::Impl {
  std::unique_ptr<ProximityHashTable> pht_;
  std::uint32_t min_entries_needed_{5};
  NamedVector<std::uint32_t> coarse_signifs_;
  std::vector<std::int32_t> key_indices_;
  std::vector<std::int32_t> dht_key_indices_;
  std::vector<std::string> prop_names_;
  InitialList::ChemistryHookFunctions hooks_;

  PHT_Rounder rounder_;
  CacheStats stats_{};
  std::uint32_t interpolations_{0};
  double interp_time_{0.0};
  std::unordered_map<int, std::vector<InterpolationEngine::Mapping>> to_calc_cache_;

  std::uint32_t input_count_{0};
  std::uint32_t output_count_{0};

  Impl(std::uint32_t entries_per_bucket, std::uint64_t size_bytes,
       std::uint32_t min_entries_needed, DHT *source_dht,
       const NamedVector<std::uint32_t> &coarse_signifs,
       const std::vector<std::int32_t> &pht_key_indices,
       const std::vector<std::int32_t> &dht_key_indices,
       const std::vector<std::string> &prop_names,
       const InitialList::ChemistryHookFunctions &hooks,
       MPI_Comm comm)
      : min_entries_needed_(min_entries_needed),
        coarse_signifs_(coarse_signifs),
        key_indices_(pht_key_indices),
        dht_key_indices_(dht_key_indices.empty() ? pht_key_indices : dht_key_indices),
        prop_names_(prop_names),
        hooks_(hooks),
        input_count_(static_cast<std::uint32_t>(dht_key_indices_.size())),
        output_count_(static_cast<std::uint32_t>(prop_names.size())) {

    const uint32_t key_size =
        static_cast<uint32_t>(coarse_signifs.size() * sizeof(Lookup_Keyelement) + sizeof(double));
    const uint32_t data_size = sizeof(DHT_Location);

    pht_ = std::make_unique<ProximityHashTable>(
        key_size, data_size, entries_per_bucket, size_bytes, comm);

    if (source_dht) {
      pht_->setSourceDHT(source_dht);
    }
  }

  LookupKey roundKey(const LookupKey &in_key) const {
    LookupKey out_key;
    if (in_key.empty()) {
      return out_key;
    }

    out_key.reserve(key_indices_.size() + 1);

    for (std::size_t i = 0; i < key_indices_.size(); i++) {
      if (key_indices_[i] < 0 ||
          static_cast<std::size_t>(key_indices_[i]) >= in_key.size()) {
        return {};
      }
      out_key.push_back(
          rounder_.round(in_key[key_indices_[i]], coarse_signifs_[i]));
    }

    // Preserve timestep
    out_key.push_back(in_key.back());

    return out_key;
  }
};

PhtCache::PhtCache(std::uint32_t entries_per_bucket, std::uint64_t size_bytes,
                   std::uint32_t min_entries_needed, DHT *source_dht,
                   const NamedVector<std::uint32_t> &coarse_signifs,
                   const std::vector<std::int32_t> &pht_key_indices,
                   const std::vector<std::int32_t> &dht_key_indices,
                   const std::vector<std::string> &prop_names,
                   const InitialList::ChemistryHookFunctions &hooks,
                   MPI_Comm comm)
    : impl_(std::make_unique<Impl>(entries_per_bucket, size_bytes,
                                   min_entries_needed, source_dht,
                                   coarse_signifs, pht_key_indices,
                                   dht_key_indices, prop_names,
                                   hooks, comm)) {}

PhtCache::~PhtCache() = default;

bool PhtCache::lookup(const std::vector<double> & /* input_key */,
                      ChemistryResult & /* result */) {
  // PhtCache is designed for batch WorkPackage evaluation via evaluateWorkPackage
  return false;
}

void PhtCache::store(const std::vector<double> & /* input_key */,
                     const ChemistryResult & /* result */) {
  // Pht stores locations via writeLocation
}

void PhtCache::clear() {
  if (impl_->pht_ && impl_->pht_->getDHTObject()) {
    DHT_flush(impl_->pht_->getDHTObject());
  }
  impl_->stats_ = CacheStats{};
}

CacheStats PhtCache::getStats() const {
  return impl_->stats_;
}

LookupKey PhtCache::roundKey(const LookupKey &fine_key) const {
  return impl_->roundKey(fine_key);
}

void PhtCache::writeLocation(const LookupKey &fine_key, DHT_Location location) {
  if (!impl_->pht_) {
    return;
  }
  LookupKey coarse_key = impl_->roundKey(fine_key);
  impl_->pht_->writeLocationToPHT(coarse_key, location);
}

void PhtCache::evaluateWorkPackage(WorkPackage &wp,
                                   const std::vector<LookupKey> &fine_keys) {
  if (!impl_->pht_ || fine_keys.size() != wp.size) {
    return;
  }

  for (std::size_t wp_i = 0; wp_i < wp.size; ++wp_i) {
    if (wp.input[wp_i].empty() || wp.input[wp_i][0] != 2) {
      continue;
    }

    if (wp.mapping[wp_i] != CHEM_PQC || fine_keys[wp_i].empty()) {
      continue;
    }

    LookupKey coarse_key = impl_->roundKey(fine_keys[wp_i]);
    if (coarse_key.empty()) {
      continue;
    }

    auto pht_result = impl_->pht_->query(
        coarse_key, impl_->min_entries_needed_, impl_->input_count_,
        impl_->output_count_);

    if (pht_result.size < impl_->min_entries_needed_) {
      impl_->stats_.misses++;
      continue;
    }

    if (impl_->hooks_.interp_pre.isValid()) {
      try {
        NamedVector<double> nv_in(impl_->prop_names_, wp.input[wp_i]);
        std::vector<int> rm_indices = Rcpp::as<std::vector<int>>(
            impl_->hooks_.interp_pre(nv_in, pht_result.in_values));

        pht_result.size -= static_cast<std::uint32_t>(rm_indices.size());
        if (pht_result.size < impl_->min_entries_needed_) {
          impl_->stats_.misses++;
          continue;
        }

        for (const auto &index : rm_indices) {
          if (index > 0 &&
              index <= static_cast<int>(pht_result.in_values.size())) {
            pht_result.in_values.erase(
                std::next(pht_result.in_values.begin(), index - 1));
            pht_result.out_values.erase(
                std::next(pht_result.out_values.begin(), index - 1));
          }
        }
      } catch (const std::exception &e) {
        std::cerr << "PHT: Warning: Exception in interp_pre hook: " << e.what()
                  << std::endl;
      } catch (...) {
        std::cerr << "PHT: Warning: Unknown exception in interp_pre hook"
                  << std::endl;
      }
    }

#ifdef POET_PHT_ADD
    impl_->pht_->incrementReadCounter(impl_->roundKey(coarse_key));
#endif

    const int cell_id = static_cast<int>(wp.input[wp_i][0]);
    if (!impl_->to_calc_cache_.contains(cell_id)) {
      std::vector<InterpolationEngine::Mapping> keep_mapping;
      for (std::size_t i = 0; i < impl_->dht_key_indices_.size(); i++) {
        const auto prop_idx = impl_->dht_key_indices_[i];
        if (prop_idx >= 0 &&
            static_cast<std::size_t>(prop_idx) < wp.input[wp_i].size()) {
          if (!std::isnan(wp.input[wp_i][prop_idx])) {
            keep_mapping.push_back({static_cast<std::uint32_t>(i),
                                    static_cast<std::uint32_t>(prop_idx)});
          }
        }
      }
      impl_->to_calc_cache_[cell_id] = std::move(keep_mapping);
    }

    double start_fc = MPI_Wtime();
    std::vector<double> interpolated =
        InterpolationEngine::inverseDistanceWeighting(
            impl_->to_calc_cache_[cell_id], wp.input[wp_i],
            pht_result.in_values, pht_result.out_values);
    impl_->interp_time_ += MPI_Wtime() - start_fc;

    if (impl_->hooks_.interp_post.isValid()) {
      try {
        NamedVector<double> nv_result(impl_->prop_names_, interpolated);
        if (Rcpp::as<bool>(impl_->hooks_.interp_post(nv_result))) {
          impl_->stats_.misses++;
          continue;
        }
      } catch (const std::exception &e) {
        std::cerr << "PHT: Warning: Exception in interp_post hook: " << e.what()
                  << std::endl;
      } catch (...) {
        std::cerr << "PHT: Warning: Unknown exception in interp_post hook"
                  << std::endl;
      }
    }

    wp.output[wp_i] = std::move(interpolated);
    wp.mapping[wp_i] = CHEM_INTERP;
    impl_->interpolations_++;
    impl_->stats_.hits++;
  }
}

double PhtCache::getPHTWriteTime() const {
  return impl_->pht_ ? impl_->pht_->getPHTWriteTime() : 0.0;
}

double PhtCache::getPHTReadTime() const {
  return impl_->pht_ ? impl_->pht_->getPHTReadTime() : 0.0;
}

double PhtCache::getDHTGatherTime() const {
  return impl_->pht_ ? impl_->pht_->getDHTGatherTime() : 0.0;
}

double PhtCache::getInterpolationTime() const {
  return impl_->interp_time_;
}

std::uint32_t PhtCache::getInterpolationCount() const {
  return impl_->interpolations_;
}

std::vector<std::uint32_t> PhtCache::getLocalCacheHits() const {
  return impl_->pht_ ? impl_->pht_->getLocalCacheHits() : std::vector<std::uint32_t>{};
}

void PhtCache::resetCounter() {
  impl_->interpolations_ = 0;
  if (impl_->pht_) {
    impl_->pht_->storeAndResetCounter();
  }
}

DHT *PhtCache::getDHTObject() {
  return impl_->pht_ ? impl_->pht_->getDHTObject() : nullptr;
}

} // namespace poet

