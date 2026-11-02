#include <gtest/gtest.h>

#include <Core/SimulationLoop.hpp>
#include <Core/SimulationState.hpp>
#include <DataStructures/Field.hpp>
#include <IO/IConfigLoader.hpp>
#include <IO/IOutputSink.hpp>
#include <IO/SimulationConfig.hpp>

#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace poet;

namespace {

class MockConfigLoader : public IConfigLoader {
public:
  SimulationConfig load(const std::string &/*source*/) override {
    SimulationConfig cfg;
    cfg.out_dir = "/tmp/test";
    cfg.out_ext = "qs2";
    cfg.work_package_size = 20;
    cfg.timesteps = {60.0, 60.0, 120.0};

    std::vector<std::string> props = {"Tr", "Ch"};
    std::vector<FieldColumn> cols = {
        FieldColumn(5, 1.0), // Tr
        FieldColumn(5, 2.0)  // Ch
    };
    cfg.initial_grid = Field(5, cols, props);
    cfg.validate();
    return cfg;
  }
};

class MockOutputSink : public IOutputSink {
public:
  std::vector<uint32_t> recorded_iterations;
  std::vector<SimulationState> recorded_states;
  std::map<std::string, double> recorded_timings;

  void writeIteration(uint32_t iteration, const SimulationState &state) override {
    recorded_iterations.push_back(iteration);
    recorded_states.push_back(state);
  }

  void writeProfiling(const std::string &/*name*/,
                      const std::map<std::string, double> &timings) override {
    recorded_timings = timings;
  }
};

Field createDummyField(uint32_t cells) {
  return Field(cells, {FieldColumn(cells, 1.0)}, {"SpeciesA"});
}

} // namespace

TEST(SimulationConfigTest, ValidateCorrectConfigPasses) {
  SimulationConfig cfg;
  cfg.timesteps = {1.0, 2.0, 3.0};
  cfg.work_package_size = 50;
  cfg.initial_grid = createDummyField(5);

  EXPECT_NO_THROW(cfg.validate());
}

TEST(SimulationConfigTest, ValidateEmptyTimestepsThrows) {
  SimulationConfig cfg;
  cfg.timesteps = {};
  cfg.work_package_size = 50;
  cfg.initial_grid = createDummyField(5);

  EXPECT_THROW(cfg.validate(), std::invalid_argument);
}

TEST(SimulationConfigTest, ValidateNonPositiveTimestepThrows) {
  SimulationConfig cfg;
  cfg.timesteps = {1.0, 0.0, 3.0};
  cfg.work_package_size = 50;
  cfg.initial_grid = createDummyField(5);

  EXPECT_THROW(cfg.validate(), std::invalid_argument);

  cfg.timesteps = {1.0, -2.5};
  EXPECT_THROW(cfg.validate(), std::invalid_argument);
}

TEST(SimulationConfigTest, ValidateZeroWorkPackageSizeThrows) {
  SimulationConfig cfg;
  cfg.timesteps = {1.0};
  cfg.work_package_size = 0;
  cfg.initial_grid = createDummyField(5);

  EXPECT_THROW(cfg.validate(), std::invalid_argument);
}

TEST(SimulationConfigTest, ValidateEmptyGridThrows) {
  SimulationConfig cfg;
  cfg.timesteps = {1.0};
  cfg.work_package_size = 10;
  cfg.initial_grid = Field();

  EXPECT_THROW(cfg.validate(), std::invalid_argument);
}

TEST(OutputSinkTest, NullOutputSinkNoOp) {
  NullOutputSink sink;
  SimulationState state(createDummyField(2), createDummyField(2));

  EXPECT_NO_THROW(sink.writeIteration(1, state));
  EXPECT_NO_THROW(sink.writeProfiling("timings", {{"step", 0.5}}));
}

TEST(SimulationEngineTest, RunHeadlessCoupledSimulation) {
  MockConfigLoader loader;
  SimulationConfig cfg = loader.load("dummy_input.R");
  EXPECT_EQ(cfg.timesteps.size(), 3);

  // Setup simulation state from configuration
  Field trans_field = cfg.initial_grid;
  Field chem_field = cfg.initial_grid;
  SimulationState state(trans_field, chem_field);

  auto sink = std::make_shared<MockOutputSink>();

  // Assemble simulation loop
  SimulationLoop loop;

  // Transport step: increments Tr column
  loop.setTransportStep([](double dt, SimulationState &st) {
    for (auto &val : st.getTransportField()["Tr"]) {
      val += dt * 0.1;
    }
  });

  // Chemistry step: synchronizes transport and simulates reaction
  loop.setChemistryStep([](double /*dt*/, SimulationState &st) {
    st.syncTransportToChemistry();
    for (auto &val : st.getChemistryField()["Ch"]) {
      val += 0.5;
    }
    st.syncChemistryToTransport();
  });

  // Register output sink as hook on ITERATION_END
  class OutputHook : public ISimulationHook {
  public:
    explicit OutputHook(std::shared_ptr<IOutputSink> sink) : sink_(std::move(sink)) {}
    void onEvent(SimulationEvent event, const IterationContext &ctx,
                 SimulationState &st) override {
      if (event == SimulationEvent::ITERATION_END && sink_) {
        sink_->writeIteration(ctx.iteration, st);
      }
    }
  private:
    std::shared_ptr<IOutputSink> sink_;
  };

  loop.registerHook(SimulationEvent::ITERATION_END, std::make_shared<OutputHook>(sink));

  // Run the 3-step simulation
  loop.run(cfg.timesteps, state);

  // Verify that all 3 iterations were recorded by the sink
  ASSERT_EQ(sink->recorded_iterations.size(), 3);
  EXPECT_EQ(sink->recorded_iterations[0], 1);
  EXPECT_EQ(sink->recorded_iterations[1], 2);
  EXPECT_EQ(sink->recorded_iterations[2], 3);

  // State after 3 steps (dt = 60, 60, 120 -> total dt = 240)
  // Tr increased by 240 * 0.1 = 24 -> 1.0 + 24 = 25.0
  // Ch increased by 3 * 0.5 = 1.5 -> 2.0 + 1.5 = 3.5
  for (const auto &val : state.getTransportField()["Tr"]) {
    EXPECT_DOUBLE_EQ(val, 25.0);
  }
  for (const auto &val : state.getChemistryField()["Ch"]) {
    EXPECT_DOUBLE_EQ(val, 3.5);
  }
}
