#ifndef POET_SURROGATES_PROXIMITY_HASH_TABLE_HPP_
#define POET_SURROGATES_PROXIMITY_HASH_TABLE_HPP_

/**
 * @file ProximityHashTable.hpp
 * @brief Distributed Proximity Hash Table (PHT) for fast spatial multi-point gathering.
 * @author POET Development Team
 * @date 2026
 */

#include "Chemistry/Surrogates/DHT/DHT.h"
#include "Chemistry/Surrogates/Keys/LookupKey.hpp"
#include "Chemistry/Surrogates/Keys/Rounding.hpp"

#include <cstdint>
#include <list>
#include <memory>
#include <mpi.h>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace poet {

using DHT_Location = std::pair<std::uint32_t, std::uint32_t>;

/**
 * @class ProximityHashTable
 * @brief Spatially indexed distributed hash table storing point references for surrogate interpolation.
 */
class ProximityHashTable {
public:
  using bucket_indicator = std::uint64_t;

  struct PHT_Result {
    std::uint32_t size{0};
    std::vector<std::vector<double>> in_values;
    std::vector<std::vector<double>> out_values;

    std::uint32_t getMemSize() const {
      std::uint32_t sum{0};
      for (const auto &results : out_values) {
        sum += static_cast<std::uint32_t>(results.size() * sizeof(double));
      }
      return sum;
    }
  };

  ProximityHashTable(uint32_t key_size, uint32_t data_size,
                     uint32_t entry_count, uint32_t size_per_process,
                     MPI_Comm communicator);
  ~ProximityHashTable();

  ProximityHashTable &operator=(const ProximityHashTable &) = delete;
  ProximityHashTable(const ProximityHashTable &) = delete;

  void setSourceDHT(DHT *src) {
    this->source_dht = src;
    this->dht_key_count = src->key_size / sizeof(Lookup_Keyelement);
    this->dht_data_count = src->data_size / sizeof(double);
    this->dht_buffer.resize(src->data_size + src->key_size);
  }

  void writeLocationToPHT(LookupKey key, DHT_Location location);

  const PHT_Result &query(const LookupKey &key,
                          std::uint32_t min_entries_needed,
                          std::uint32_t input_count,
                          std::uint32_t output_count);

  std::uint64_t getLocations(const LookupKey &key);

  void getEntriesFromLocation(const PHT_Result &locations,
                              const std::vector<uint32_t> &signif);

  void writeStats() { DHT_print_statistics(this->prox_ht); }

  DHT *getDHTObject() { return this->prox_ht; }

  double getPHTWriteTime() const { return this->pht_write_t; }
  double getPHTReadTime() const { return this->pht_read_t; }
  double getDHTGatherTime() const { return this->pht_gather_dht_t; }

  std::vector<std::uint32_t> getLocalCacheHits() const {
    return this->all_cache_hits;
  }

  void storeAndResetCounter() {
    all_cache_hits.push_back(cache_hits);
    cache_hits = 0;
  }

#if POET_PHT_ADD
  void incrementReadCounter(const LookupKey &key);
#endif

private:
  enum { INTERP_CB_OK, INTERP_CB_FULL, INTERP_CB_ALREADY_IN };

  static int PHT_callback_function(int in_data_size, void *in_data,
                                   int out_data_size, void *out_data);

  static std::vector<double> convertKeysFromDHT(Lookup_Keyelement *keys_in,
                                                std::uint32_t key_size);

  static bool similarityCheck(const LookupKey &fine, const LookupKey &coarse,
                              const std::vector<uint32_t> &signif);

  char *bucket_store{nullptr};

  class Cache
      : private std::unordered_map<LookupKey, PHT_Result, LookupKeyHasher> {
  public:
    void operator()(const LookupKey &key, const PHT_Result val);
    std::pair<bool, PHT_Result> operator[](const LookupKey &key);
    void flush() { this->clear(); }

  private:
    static constexpr std::int64_t MAX_CACHE_SIZE = 100E6;
    std::int64_t free_mem{MAX_CACHE_SIZE};
    std::list<LookupKey> lru_queue;
    using lru_iterator = typename std::list<LookupKey>::iterator;
    std::unordered_map<LookupKey, lru_iterator, LookupKeyHasher> keyfinder;
  };

  Cache localCache;
  DHT *prox_ht{nullptr};
  std::uint32_t dht_evictions{0};
  DHT *source_dht{nullptr};

  PHT_Result lookup_results;
  std::vector<char> dht_buffer;

  std::uint32_t dht_key_count{0};
  std::uint32_t dht_data_count{0};

  MPI_Comm communicator;

  double pht_write_t{0.0};
  double pht_read_t{0.0};
  double pht_gather_dht_t{0.0};

  std::uint32_t cache_hits{0};
  std::vector<std::uint32_t> all_cache_hits{};
};

} // namespace poet

#endif // POET_SURROGATES_PROXIMITY_HASH_TABLE_HPP_

