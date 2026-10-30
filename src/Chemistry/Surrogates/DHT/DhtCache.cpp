#include "DhtCache.hpp"

#include "Chemistry/Surrogates/DHT/HashFunctions.hpp"

#include <Rcpp.h>
#include <iostream>
#include <stdexcept>

namespace poet {

struct DhtCache::Impl {
  MPI_Comm comm_{MPI_COMM_WORLD};
  uint64_t size_bytes_{0};
  KeyBuilder key_builder_;
  RateTransformer rate_transformer_;
  uint32_t data_count_{0};
  std::vector<std::string> output_names_;
  InitialList::ChemistryHookFunctions hooks_;

  DHT *dht_object_{nullptr};
  CacheStats stats_{};

  std::vector<LookupKey> last_keys_;
  std::vector<DHT_Location> last_locations_;
  std::vector<bool> last_filled_mask_;

  Impl(MPI_Comm comm, uint64_t size_bytes, KeyBuilder key_builder,
       RateTransformer rate_transformer, uint32_t data_count,
       std::vector<std::string> output_names,
       InitialList::ChemistryHookFunctions hooks)
      : comm_(comm), size_bytes_(size_bytes),
        key_builder_(std::move(key_builder)),
        rate_transformer_(std::move(rate_transformer)),
        data_count_(data_count),
        output_names_(std::move(output_names)),
        hooks_(std::move(hooks)) {
    const uint32_t key_elements = key_builder_.getKeyCount() + 1;
    const uint32_t key_size = key_elements * sizeof(Lookup_Keyelement);
    const uint32_t data_size =
        static_cast<uint32_t>(rate_transformer_.getStorageSize() * sizeof(double));

    uint32_t buckets = 0;
    if (data_size + key_size > 0) {
      buckets = static_cast<uint32_t>(size_bytes_ / (data_size + key_size));
    }
    if (buckets == 0) {
      buckets = 1000;
    }

    dht_object_ = DHT_create(comm_, buckets, data_size, key_size,
                             &poet::Murmur2_64A);
  }

  ~Impl() {
    if (dht_object_) {
      int evictions = 0;
      int readerrors = 0;
      DHT_free(dht_object_, &evictions, &readerrors);
      stats_.evictions += evictions;
      dht_object_ = nullptr;
    }
  }

  bool lookupSingle(const std::vector<double> &input_key, double dt,
                    ChemistryResult &result) {
    if (!dht_object_) {
      stats_.misses++;
      return false;
    }

    LookupKey key = key_builder_.buildKey(input_key, dt);
    std::vector<double> buffer(rate_transformer_.getStorageSize());

    int res = DHT_read(dht_object_, key.data(), buffer.data());
    if (res == DHT_SUCCESS) {
      stats_.hits++;
      result.concentrations =
          rate_transformer_.transformFromStorage(buffer, input_key);
      result.source = CHEM_DHT;
      return true;
    }

    stats_.misses++;
    return false;
  }

  void storeSingle(const std::vector<double> &input_key, double dt,
                   const ChemistryResult &result) {
    if (!dht_object_) {
      return;
    }

    LookupKey key = key_builder_.buildKey(input_key, dt);
    std::vector<double> data =
        rate_transformer_.transformForStorage(input_key, result.concentrations);

    uint32_t proc = 0;
    uint32_t index = 0;
    int res = DHT_write(dht_object_, key.data(), data.data(), &proc, &index);

    if (res == DHT_WRITE_SUCCESS_WITH_EVICTION) {
      stats_.evictions++;
    }
  }
};

DhtCache::DhtCache(MPI_Comm comm, uint64_t size_bytes, KeyBuilder key_builder,
                   RateTransformer rate_transformer, uint32_t data_count,
                   std::vector<std::string> output_names,
                   InitialList::ChemistryHookFunctions hooks)
    : impl_(std::make_unique<Impl>(
          comm, size_bytes, std::move(key_builder),
          std::move(rate_transformer), data_count,
          std::move(output_names), std::move(hooks))) {}

DhtCache::~DhtCache() = default;

bool DhtCache::lookup(const std::vector<double> &input_key,
                      ChemistryResult &result) {
  return impl_->lookupSingle(input_key, 0.0 /* default dt */, result);
}

void DhtCache::store(const std::vector<double> &input_key,
                     const ChemistryResult &result) {
  impl_->storeSingle(input_key, 0.0 /* default dt */, result);
}

void DhtCache::clear() {
  if (impl_->dht_object_) {
    DHT_flush(impl_->dht_object_);
  }
  impl_->stats_ = CacheStats{};
}

CacheStats DhtCache::getStats() const {
  return impl_->stats_;
}

void DhtCache::resetCounter() {
  impl_->stats_ = CacheStats{};
}

uint64_t DhtCache::getHits() const {
  return impl_->stats_.hits;
}

uint64_t DhtCache::getEvictions() const {
  return impl_->stats_.evictions;
}

void DhtCache::prepareKeys(const WorkPackage &wp, double dt) {
  const std::size_t count = wp.size;
  impl_->last_keys_.resize(count);
  for (std::size_t i = 0; i < count; ++i) {
    impl_->last_keys_[i] = impl_->key_builder_.buildKey(wp.input[i], dt);
  }
}

void DhtCache::checkWorkPackage(WorkPackage &wp, double dt) {
  prepareKeys(wp, dt);

  if (!impl_->dht_object_) {
    return;
  }

  const std::size_t count = wp.size;
  std::vector<double> buffer(impl_->rate_transformer_.getStorageSize());

  for (std::size_t i = 0; i < count; ++i) {
    if (wp.input[i].empty() || wp.input[i][0] != 2) {
      continue;
    }

    int res = DHT_read(impl_->dht_object_, impl_->last_keys_[i].data(), buffer.data());

    if (res == DHT_SUCCESS) {
      wp.output[i] =
          impl_->rate_transformer_.transformFromStorage(buffer, wp.input[i]);
      wp.mapping[i] = CHEM_DHT;
      impl_->stats_.hits++;
    } else {
      impl_->stats_.misses++;
    }
  }
}

void DhtCache::fillFromWorkPackage(const WorkPackage &wp, double dt) {
  if (!impl_->dht_object_) {
    return;
  }

  const std::size_t count = wp.size;
  impl_->last_locations_.resize(count);
  impl_->last_filled_mask_.assign(count, false);

  for (std::size_t i = 0; i < count; ++i) {
    if (wp.mapping[i] != CHEM_PQC) {
      continue;
    }

    if (wp.input[i].empty() || wp.input[i][0] != 2) {
      continue;
    }

    if (impl_->hooks_.dht_fill.isValid() && !impl_->output_names_.empty()) {
      try {
        NamedVector<double> old_values(impl_->output_names_, wp.input[i]);
        NamedVector<double> new_values(impl_->output_names_, wp.output[i]);

        if (Rcpp::as<bool>(impl_->hooks_.dht_fill(old_values, new_values))) {
          continue;
        }
      } catch (const std::exception &e) {
        std::cerr << "DHT: Warning: Exception in dht_fill hook: " << e.what()
                  << std::endl;
      } catch (...) {
        std::cerr << "DHT: Warning: Unknown exception in dht_fill hook"
                  << std::endl;
      }
    }

    LookupKey key = (impl_->last_keys_.size() == count)
                        ? impl_->last_keys_[i]
                        : impl_->key_builder_.buildKey(wp.input[i], dt);

    std::vector<double> data =
        impl_->rate_transformer_.transformForStorage(wp.input[i], wp.output[i]);

    uint32_t proc = 0;
    uint32_t index = 0;
    int res = DHT_write(impl_->dht_object_, key.data(), data.data(), &proc, &index);

    impl_->last_locations_[i] = {proc, index};
    impl_->last_filled_mask_[i] = true;

    if (res == DHT_WRITE_SUCCESS_WITH_EVICTION) {
      impl_->stats_.evictions++;
    }
  }
}

int DhtCache::tableToFile(const std::string &filename) {
  if (!impl_->dht_object_) {
    return -1;
  }
  return DHT_to_file(impl_->dht_object_, filename.c_str());
}

int DhtCache::fileToTable(const std::string &filename) {
  if (!impl_->dht_object_) {
    return -1;
  }
  return DHT_from_file(impl_->dht_object_, filename.c_str());
}

void DhtCache::writeStats() {
  if (impl_->dht_object_) {
    DHT_print_statistics(impl_->dht_object_);
  }
}

MPI_Comm DhtCache::getCommunicator() const {
  return impl_->comm_;
}

DHT *DhtCache::getDHTObject() const {
  return impl_->dht_object_;
}

void *DhtCache::getRawDhtObject() const {
  return impl_->dht_object_;
}

const KeyBuilder &DhtCache::getKeyBuilder() const {
  return impl_->key_builder_;
}

const RateTransformer &DhtCache::getRateTransformer() const {
  return impl_->rate_transformer_;
}

const std::vector<LookupKey> &DhtCache::getLastKeys() const {
  return impl_->last_keys_;
}

const std::vector<DHT_Location> &DhtCache::getLastLocations() const {
  return impl_->last_locations_;
}

const std::vector<bool> &DhtCache::getLastFilledMask() const {
  return impl_->last_filled_mask_;
}

} // namespace poet
