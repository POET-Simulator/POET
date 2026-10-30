#include <gtest/gtest.h>

#include "Chemistry/Surrogates/Keys/KeyBuilder.hpp"

using namespace poet;

TEST(KeyBuilderTest, BasicKeyConstruction) {
  // key indices: species at index 1 and index 2
  std::vector<std::int32_t> key_indices = {1, 2};
  std::vector<uint32_t> signif = {3, 4};
  std::vector<uint32_t> prop_types = {DHT_TYPE_DEFAULT, DHT_TYPE_DEFAULT};

  KeyBuilder builder(key_indices, signif, prop_types);
  EXPECT_EQ(builder.getKeyCount(), 2u);

  std::vector<double> cell = {0.0, 1.2345, 0.054321, 99.9};
  double dt = 3600.0;

  LookupKey key = builder.buildKey(cell, dt);
  // Key size: key_count (2) + dt (1) = 3 elements
  ASSERT_EQ(key.size(), 3u);

  // Check species 1 (1.2345 with 3 sig digits -> 123 * 10^0)
  EXPECT_EQ(key[0].sc_notation.significant, 123);
  EXPECT_EQ(key[0].sc_notation.exp, 0);

  // Check species 2 (0.054321 with 4 sig digits -> 5432 * 10^-2)
  EXPECT_EQ(key[1].sc_notation.significant, 5432);
  EXPECT_EQ(key[1].sc_notation.exp, -2);

  // Check dt
  EXPECT_DOUBLE_EQ(key[2].fp_element, 3600.0);
}

TEST(KeyBuilderTest, TotalSpeciesWithBaseOffset) {
  std::vector<std::int32_t> key_indices = {1};
  std::vector<uint32_t> signif = {4};
  std::vector<uint32_t> prop_types = {DHT_TYPE_TOTAL};
  std::array<double, 2> base_totals = {100.0, 50.0};

  KeyBuilder builder(key_indices, signif, prop_types, base_totals);

  std::vector<double> cell = {0.0, 100.1234};
  double dt = 10.0;

  LookupKey key = builder.buildKey(cell, dt);
  ASSERT_EQ(key.size(), 2u);

  // 100.1234 - 100.0 = 0.1234 -> 1234 * 10^-1
  EXPECT_EQ(key[0].sc_notation.significant, 1234);
  EXPECT_EQ(key[0].sc_notation.exp, -1);
  EXPECT_DOUBLE_EQ(key[1].fp_element, 10.0);
}

TEST(KeyBuilderTest, HeterogeneityIdInclusion) {
  std::vector<std::int32_t> key_indices = {1};
  std::vector<uint32_t> signif = {3};
  std::vector<uint32_t> prop_types = {DHT_TYPE_DEFAULT};

  KeyBuilder builder(key_indices, signif, prop_types, {0.0, 0.0}, true /* has_het_ids */);

  std::vector<double> cell = {42.0, 5.0};
  double dt = 1.0;

  LookupKey key = builder.buildKey(cell, dt);
  // size: 1 (species) + 1 (dt) + 1 (het_id) = 3
  ASSERT_EQ(key.size(), 3u);
  EXPECT_DOUBLE_EQ(key[1].fp_element, 1.0);
  EXPECT_DOUBLE_EQ(key[2].fp_element, 42.0);
}

