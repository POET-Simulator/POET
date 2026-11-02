#include <gtest/gtest.h>

#include <Chemistry/Surrogates/AiSurrogateHook.hpp>
#include <Chemistry/Surrogates/IChemistryCache.hpp>
#include <Core/SimulationState.hpp>
#include <DataStructures/Field.hpp>

#include <map>
#include <string>
#include <vector>

using namespace poet;

namespace {

class InMemoryTestCache : public IChemistryCache {
public:
  bool lookup(const std::vector<double> &key, ChemistryResult &result) override {
    auto it = store_.find(key);
    if (it != store_.end()) {
      stats_.hits++;
      result = it->second;
      return true;
    }
    stats_.misses++;
    return false;
  }

  void store(const std::vector<double> &key, const ChemistryResult &result) override {
    store_[key] = result;
  }

  void clear() override {
    store_.clear();
    stats_ = CacheStats{};
  }

  CacheStats getStats() const override { return stats_; }

private:
  std::map<std::vector<double>, ChemistryResult> store_;
  CacheStats stats_;
};

SimulationState createDummyState() {
  Field f1(2, {FieldColumn(2, 1.0)}, {"Tr"});
  Field f2(2, {FieldColumn(2, 2.0)}, {"Ch"});
  return SimulationState(f1, f2);
}

} // namespace

TEST(ChemistryCacheTest, HitsAndMissesContract) {
  InMemoryTestCache cache;
  ChemistryResult res;

  std::vector<double> key1 = {1.0, 2.0, 3.0};
  std::vector<double> key2 = {4.0, 5.0, 6.0};

  // Initially miss
  EXPECT_FALSE(cache.lookup(key1, res));
  EXPECT_EQ(cache.getStats().misses, 1);
  EXPECT_EQ(cache.getStats().hits, 0);

  // Store result
  ChemistryResult stored_res;
  stored_res.concentrations = {10.0, 20.0, 30.0};
  stored_res.source = CHEM_DHT;
  cache.store(key1, stored_res);

  // Now hit
  EXPECT_TRUE(cache.lookup(key1, res));
  EXPECT_EQ(cache.getStats().hits, 1);
  EXPECT_EQ(cache.getStats().misses, 1);
  EXPECT_DOUBLE_EQ(res.concentrations[0], 10.0);
  EXPECT_DOUBLE_EQ(res.concentrations[1], 20.0);
  EXPECT_DOUBLE_EQ(res.concentrations[2], 30.0);
  EXPECT_EQ(res.source, CHEM_DHT);

  // Other key is still a miss
  EXPECT_FALSE(cache.lookup(key2, res));
  EXPECT_EQ(cache.getStats().misses, 2);
}

TEST(ChemistryCacheTest, StatsHitRateAndClear) {
  InMemoryTestCache cache;
  ChemistryResult res;

  std::vector<double> key = {1.0, 1.0};
  cache.store(key, {{2.0, 2.0}, CHEM_DHT});

  // 2 hits, 1 miss
  cache.lookup(key, res);
  cache.lookup(key, res);
  cache.lookup({9.9, 9.9}, res);

  auto stats = cache.getStats();
  EXPECT_EQ(stats.hits, 2);
  EXPECT_EQ(stats.misses, 1);
  EXPECT_NEAR(stats.hit_rate(), 2.0 / 3.0, 1e-9);

  // Clear cache
  cache.clear();
  EXPECT_EQ(cache.getStats().hits, 0);
  EXPECT_EQ(cache.getStats().misses, 0);
  EXPECT_FALSE(cache.lookup(key, res));
}

TEST(AiSurrogateHookTest, DisabledHookIsNoOp) {
  bool predict_called = false;
  bool train_called = false;

  AiSurrogateHook hook(false, {"Ch"});
  hook.setPredictFunction([&](SimulationState &, const std::vector<std::string> &) {
    predict_called = true;
    return std::vector<int>{1, 1};
  });
  hook.setTrainFunction([&](SimulationState &, const std::vector<std::string> &) {
    train_called = true;
  });

  SimulationState state = createDummyState();
  IterationContext ctx{1, 1, 1.0, 0.0};

  hook.onEvent(SimulationEvent::PRE_CHEMISTRY, ctx, state);
  hook.onEvent(SimulationEvent::POST_CHEMISTRY, ctx, state);

  EXPECT_FALSE(predict_called);
  EXPECT_FALSE(train_called);
  EXPECT_TRUE(hook.getLastValidityVector().empty());
}

TEST(AiSurrogateHookTest, EnabledHookExecution) {
  bool predict_called = false;
  bool train_called = false;

  AiSurrogateHook hook(true, {"Ch"});
  hook.setPredictFunction([&](SimulationState &, const std::vector<std::string> &species) {
    predict_called = true;
    EXPECT_EQ(species.size(), 1);
    EXPECT_EQ(species[0], "Ch");
    return std::vector<int>{1, 0};
  });
  hook.setTrainFunction([&](SimulationState &, const std::vector<std::string> &species) {
    train_called = true;
    EXPECT_EQ(species.size(), 1);
    EXPECT_EQ(species[0], "Ch");
  });

  SimulationState state = createDummyState();
  IterationContext ctx{1, 1, 1.0, 0.0};

  hook.onEvent(SimulationEvent::PRE_CHEMISTRY, ctx, state);
  EXPECT_TRUE(predict_called);
  ASSERT_EQ(hook.getLastValidityVector().size(), 2);
  EXPECT_EQ(hook.getLastValidityVector()[0], 1);
  EXPECT_EQ(hook.getLastValidityVector()[1], 0);

  hook.onEvent(SimulationEvent::POST_CHEMISTRY, ctx, state);
  EXPECT_TRUE(train_called);
}
