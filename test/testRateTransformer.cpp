#include <gtest/gtest.h>

#include "Chemistry/Surrogates/Transformations/RateTransformer.hpp"

using namespace poet;

TEST(RateTransformerTest, PassThroughWithoutInterpolation) {
  std::vector<std::int32_t> key_indices = {0, 1};
  RateTransformer transformer(key_indices, 3 /* data_count */, false /* with_interp */);

  EXPECT_EQ(transformer.getStorageSize(), 3u);
  EXPECT_FALSE(transformer.isInterpolationEnabled());

  std::vector<double> initial = {1.0, 2.0, 3.0};
  std::vector<double> equilibrated = {1.5, 2.5, 3.5};

  auto stored = transformer.transformForStorage(initial, equilibrated);
  EXPECT_EQ(stored, equilibrated);

  auto restored = transformer.transformFromStorage(stored, initial);
  EXPECT_EQ(restored, equilibrated);
}

TEST(RateTransformerTest, StorageTransformationWithInterpolation) {
  // key indices: 0 and 2
  std::vector<std::int32_t> key_indices = {0, 2};
  RateTransformer transformer(key_indices, 3 /* data_count */, true /* with_interp */);

  // Storage size: prefix_size (2) + data_count (3) = 5
  EXPECT_EQ(transformer.getStorageSize(), 5u);
  EXPECT_TRUE(transformer.isInterpolationEnabled());

  std::vector<double> initial = {10.0, 20.0, 30.0};
  std::vector<double> equilibrated = {12.0, 25.0, 28.0};

  auto stored = transformer.transformForStorage(initial, equilibrated);
  ASSERT_EQ(stored.size(), 5u);

  // Prefix elements: initial[0] and initial[2]
  EXPECT_DOUBLE_EQ(stored[0], 10.0);
  EXPECT_DOUBLE_EQ(stored[1], 30.0);

  // Storage data elements:
  // stored[2 + 0] = equilibrated[0] - initial[0] = 12.0 - 10.0 = 2.0
  EXPECT_DOUBLE_EQ(stored[2], 2.0);
  // stored[2 + 1] = equilibrated[1] (not in key_indices) = 25.0
  EXPECT_DOUBLE_EQ(stored[3], 25.0);
  // stored[2 + 2] = equilibrated[2] - initial[2] = 28.0 - 30.0 = -2.0
  EXPECT_DOUBLE_EQ(stored[4], -2.0);
}

