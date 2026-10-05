#include <gtest/gtest.h>

#include <Core/ISimulationHook.hpp>
#include <Core/SimulationLoop.hpp>
#include <Core/SimulationState.hpp>
#include <DataStructures/Field.hpp>

#include <memory>
#include <stdexcept>
#include <vector>

using namespace poet;

namespace {

class SequenceRecorderHook : public ISimulationHook {
public:
  std::vector<SimulationEvent> events;
  std::vector<IterationContext> contexts;

  void onEvent(SimulationEvent event, const IterationContext &ctx,
               SimulationState &state) override {
    events.push_back(event);
    contexts.push_back(ctx);
  }
};

SimulationState createDummyState() {
  Field f1(2, {FieldColumn(2, 1.0)}, {"Tr"});
  Field f2(2, {FieldColumn(2, 2.0)}, {"Ch"});
  return SimulationState(f1, f2);
}

} // namespace

TEST(SimulationLoopTest, ExactEventCallSequence) {
  SimulationLoop loop;
  auto recorder = std::make_shared<SequenceRecorderHook>();
  loop.registerHook(recorder);

  SimulationState state = createDummyState();
  std::vector<double> timesteps = {10.0, 20.0};

  loop.run(timesteps, state);

  std::vector<SimulationEvent> expected = {
      SimulationEvent::SIMULATION_START,
      // Iteration 1
      SimulationEvent::ITERATION_START,
      SimulationEvent::PRE_TRANSPORT,
      SimulationEvent::POST_TRANSPORT,
      SimulationEvent::PRE_CHEMISTRY,
      SimulationEvent::POST_CHEMISTRY,
      SimulationEvent::ITERATION_END,
      // Iteration 2
      SimulationEvent::ITERATION_START,
      SimulationEvent::PRE_TRANSPORT,
      SimulationEvent::POST_TRANSPORT,
      SimulationEvent::PRE_CHEMISTRY,
      SimulationEvent::POST_CHEMISTRY,
      SimulationEvent::ITERATION_END,
      // Simulation end
      SimulationEvent::SIMULATION_END};

  ASSERT_EQ(recorder->events.size(), expected.size());
  for (std::size_t i = 0; i < expected.size(); ++i) {
    EXPECT_EQ(recorder->events[i], expected[i]);
  }
}

TEST(SimulationLoopTest, ContextDataPropagation) {
  SimulationLoop loop;
  auto recorder = std::make_shared<SequenceRecorderHook>();
  loop.registerHook(recorder);

  SimulationState state = createDummyState();
  std::vector<double> timesteps = {10.0, 25.0};

  loop.run(timesteps, state);

  // Check first iteration PRE_TRANSPORT
  // Index 0 is SIMULATION_START, 1 is ITERATION_START, 2 is PRE_TRANSPORT
  const auto &iter1_pre = recorder->contexts[2];
  EXPECT_EQ(iter1_pre.iteration, 1);
  EXPECT_EQ(iter1_pre.max_iterations, 2);
  EXPECT_DOUBLE_EQ(iter1_pre.dt, 10.0);
  EXPECT_DOUBLE_EQ(iter1_pre.current_time, 0.0);

  // Check second iteration PRE_TRANSPORT
  // Index 7 is ITER_START, 8 is PRE_TRANSPORT
  const auto &iter2_pre = recorder->contexts[8];
  EXPECT_EQ(iter2_pre.iteration, 2);
  EXPECT_EQ(iter2_pre.max_iterations, 2);
  EXPECT_DOUBLE_EQ(iter2_pre.dt, 25.0);
  EXPECT_DOUBLE_EQ(iter2_pre.current_time, 10.0);

  // Check final SIMULATION_END context (last index)
  const auto &sim_end_ctx = recorder->contexts.back();
  EXPECT_DOUBLE_EQ(sim_end_ctx.current_time, 35.0);
}

TEST(SimulationLoopTest, StepCallbacksAndStateMutation) {
  SimulationLoop loop;
  SimulationState state = createDummyState();

  // Transport adds dt to transport field
  loop.setTransportStep([](double dt, SimulationState &st) {
    auto &f = st.getTransportField();
    for (auto &val : f["Tr"]) {
      val += dt;
    }
  });

  // Chemistry multiplies chemistry field by 2
  loop.setChemistryStep([](double dt, SimulationState &st) {
    auto &f = st.getChemistryField();
    for (auto &val : f["Ch"]) {
      val *= 2.0;
    }
  });

  // Run 1 iteration with dt=5.0
  loop.run({5.0}, state);

  // Transport started at 1.0, added 5.0 -> 6.0
  for (const auto &val : state.getTransportField()["Tr"]) {
    EXPECT_DOUBLE_EQ(val, 6.0);
  }

  // Chemistry started at 2.0, multiplied by 2.0 -> 4.0
  for (const auto &val : state.getChemistryField()["Ch"]) {
    EXPECT_DOUBLE_EQ(val, 4.0);
  }
}

TEST(SimulationLoopTest, SpecificEventSubscription) {
  SimulationLoop loop;
  auto recorder = std::make_shared<SequenceRecorderHook>();

  // Only subscribe to ITERATION_END
  loop.registerHook(SimulationEvent::ITERATION_END, recorder);

  SimulationState state = createDummyState();
  loop.run({1.0, 2.0, 3.0}, state);

  EXPECT_EQ(recorder->events.size(), 3);
  for (auto ev : recorder->events) {
    EXPECT_EQ(ev, SimulationEvent::ITERATION_END);
  }
}

TEST(SimulationLoopTest, ExceptionPropagation) {
  class ExplodingHook : public ISimulationHook {
  public:
    void onEvent(SimulationEvent event, const IterationContext &ctx,
                 SimulationState &state) override {
      if (event == SimulationEvent::PRE_CHEMISTRY) {
        throw std::runtime_error("Simulated failure in PRE_CHEMISTRY");
      }
    }
  };

  SimulationLoop loop;
  loop.registerHook(std::make_shared<ExplodingHook>());
  SimulationState state = createDummyState();

  EXPECT_THROW(loop.run({1.0}, state), std::runtime_error);
}
