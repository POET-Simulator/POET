#include <gtest/gtest.h>

#include "Chemistry/Surrogates/DHT/DhtCache.hpp"
#include "Chemistry/Surrogates/Keys/KeyBuilder.hpp"
#include "Chemistry/Surrogates/Transformations/RateTransformer.hpp"

#include <mpi.h>
#include <vector>

using namespace poet;

TEST(DhtCacheTest, BasicLookupMissAndStore) {
  MPI_Comm comm = MPI_COMM_WORLD;

  std::vector<std::int32_t> key_indices = {0, 1};
  std::vector<uint32_t> signif_vector = {3, 3};
  std::vector<uint32_t> prop_types = {0, 0};

  KeyBuilder kb(key_indices, signif_vector, prop_types);
  RateTransformer rt(key_indices, 2, false);

  DhtCache cache(comm, 1000000, std::move(kb), std::move(rt), 2);

  ChemistryResult res;
  std::vector<double> input_key = {1.234, 5.678};
  EXPECT_FALSE(cache.lookup(input_key, res));
  EXPECT_EQ(cache.getStats().misses, 1u);

  ChemistryResult to_store;
  to_store.concentrations = {2.345, 6.789};
  to_store.source = CHEM_PQC;
  cache.store(input_key, to_store);

  EXPECT_TRUE(cache.lookup(input_key, res));
  EXPECT_EQ(res.source, CHEM_DHT);
  EXPECT_NEAR(res.concentrations[0], 2.345, 1e-4);
  EXPECT_NEAR(res.concentrations[1], 6.789, 1e-4);
  EXPECT_EQ(cache.getStats().hits, 1u);
}

TEST(DhtCacheTest, FillFromWorkPackage) {
  MPI_Comm comm = MPI_COMM_WORLD;

  std::vector<std::int32_t> key_indices = {0, 1};
  std::vector<uint32_t> signif_vector = {3, 3};
  std::vector<uint32_t> prop_types = {0, 0};

  KeyBuilder kb(key_indices, signif_vector, prop_types);
  RateTransformer rt(key_indices, 2, false);

  std::vector<std::string> output_names = {"ID", "A"};
  InitialList::ChemistryHookFunctions hooks;

  DhtCache cache(comm, 1000000, std::move(kb), std::move(rt), 2, output_names,
                 hooks);

  WorkPackage wp(1);
  wp.input[0] = {2.0, 1.234};
  wp.output[0] = {2.0, 2.345};
  wp.mapping[0] = CHEM_PQC;

  EXPECT_NO_THROW(cache.fillFromWorkPackage(wp, 1.0));
  EXPECT_TRUE(cache.getLastFilledMask()[0]);
}


