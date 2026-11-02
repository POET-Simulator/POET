#include <gtest/gtest.h>

#include "Chemistry/Surrogates/SurrogatePipeline.hpp"

using namespace poet;

namespace {

class MockCache : public IChemistryCache {
public:
  bool lookup(const std::vector<double> &key, ChemistryResult &result) override {
    if (!key.empty() && key[0] == hit_trigger_) {
      stats_.hits++;
      result.concentrations = {key[0] * 10.0};
      result.source = source_tag_;
      return true;
    }
    stats_.misses++;
    return false;
  }

  void store(const std::vector<double> &, const ChemistryResult &) override {
    stored_count_++;
  }

  void clear() override {
    stats_ = CacheStats{};
    stored_count_ = 0;
  }

  CacheStats getStats() const override { return stats_; }

  double hit_trigger_{1.0};
  uint8_t source_tag_{CHEM_DHT};
  uint32_t stored_count_{0};
  CacheStats stats_{};
};

} // namespace

TEST(SurrogatePipelineTest, EmptyPipelineAlwaysMisses) {
  SurrogatePipeline pipeline(nullptr, nullptr);
  EXPECT_FALSE(pipeline.isEnabled());

  ChemistryResult res;
  EXPECT_FALSE(pipeline.lookup({1.0, 2.0}, res));
  EXPECT_EQ(pipeline.getStats().misses, 1u);
}

TEST(SurrogatePipelineTest, L2ApproxLookupOnL1Miss) {
  auto mock_l2 = std::make_shared<MockCache>();
  mock_l2->hit_trigger_ = 5.0;
  mock_l2->source_tag_ = CHEM_INTERP;

  SurrogatePipeline pipeline(nullptr, nullptr, mock_l2);
  EXPECT_TRUE(pipeline.isEnabled());

  // Key 5.0 triggers L2 hit
  ChemistryResult res;
  EXPECT_TRUE(pipeline.lookup({5.0}, res));
  EXPECT_EQ(res.source, CHEM_INTERP);
  ASSERT_EQ(res.concentrations.size(), 1u);
  EXPECT_DOUBLE_EQ(res.concentrations[0], 50.0);

  // Key 99.0 misses
  EXPECT_FALSE(pipeline.lookup({99.0}, res));
}

TEST(SurrogatePipelineTest, EvaluatePackageBatch) {
  auto mock_l2 = std::make_shared<MockCache>();
  mock_l2->hit_trigger_ = 7.0;
  mock_l2->source_tag_ = CHEM_INTERP;

  SurrogatePipeline pipeline(nullptr, nullptr, mock_l2);

  WorkPackage wp(2);
  wp.input[0] = {7.0};  // hit in L2
  wp.input[1] = {12.0}; // miss

  pipeline.evaluatePackage(wp, 1.0);

  EXPECT_EQ(wp.mapping[0], CHEM_INTERP);
  ASSERT_EQ(wp.output[0].size(), 1u);
  EXPECT_DOUBLE_EQ(wp.output[0][0], 70.0);

  EXPECT_EQ(wp.mapping[1], CHEM_PQC);

  // Commit package
  pipeline.commitPackage(wp, 1.0);
  // Only uncached cell (mapping == CHEM_PQC) should be stored in L2
  EXPECT_EQ(mock_l2->stored_count_, 1u);
}

TEST(SurrogatePipelineTest, ExactMatchingDisabledOption) {
  SurrogatePipeline pipeline_default(nullptr, nullptr, nullptr);
  EXPECT_TRUE(pipeline_default.isExactMatchingEnabled());

  SurrogatePipeline pipeline_disabled(nullptr, nullptr, nullptr, false);
  EXPECT_FALSE(pipeline_disabled.isExactMatchingEnabled());
}
