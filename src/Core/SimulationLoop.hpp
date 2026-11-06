#ifndef POET_CORE_SIMULATION_LOOP_HPP_
#define POET_CORE_SIMULATION_LOOP_HPP_

#include "ISimulationHook.hpp"
#include "SimulationState.hpp"

#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

namespace poet {

/**
 * @brief Extensible simulation driver orchestrating transport, chemistry, and hooks.
 */
class SimulationLoop {
public:
  using StepFunction = std::function<void(double dt, SimulationState &state)>;

  SimulationLoop() = default;

  /**
   * @brief Register a hook for a specific lifecycle event.
   */
  void registerHook(SimulationEvent event, std::shared_ptr<ISimulationHook> hook);

  /**
   * @brief Register a hook for all lifecycle events.
   */
  void registerHook(std::shared_ptr<ISimulationHook> hook);

  /**
   * @brief Set the physical transport step function (e.g., DiffusionModule).
   */
  void setTransportStep(StepFunction step) { transport_step_ = std::move(step); }

  /**
   * @brief Set the chemical reaction step function (e.g., WorkDispatcher).
   */
  void setChemistryStep(StepFunction step) { chemistry_step_ = std::move(step); }

  /**
   * @brief Run the simulation loop over the specified sequence of timesteps.
   *
   * @param timesteps Vector of delta-t durations in seconds
   * @param state Active simulation state container
   * @param start_iter 1-based start iteration (default 1, >1 for resumed runs)
   * @param initial_sim_time Initial cumulative simulation time in seconds (default 0.0)
   */
  void run(const std::vector<double> &timesteps, SimulationState &state,
           uint32_t start_iter = 1, double initial_sim_time = 0.0);

private:
  void notify(SimulationEvent event, const IterationContext &ctx,
              SimulationState &state);

  std::unordered_map<SimulationEvent, std::vector<std::shared_ptr<ISimulationHook>>>
      hooks_;
  StepFunction transport_step_;
  StepFunction chemistry_step_;
};

} // namespace poet

#endif // POET_CORE_SIMULATION_LOOP_HPP_
