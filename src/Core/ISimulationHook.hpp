#ifndef POET_CORE_ISIMULATION_HOOK_HPP_
#define POET_CORE_ISIMULATION_HOOK_HPP_

#include "SimulationState.hpp"

#include <cstdint>
#include <string>

namespace poet {

/**
 * @brief Simulation lifecycle events for observer hooks.
 */
enum class SimulationEvent {
  SIMULATION_START,
  ITERATION_START,
  PRE_TRANSPORT,
  POST_TRANSPORT,
  PRE_CHEMISTRY,
  POST_CHEMISTRY,
  ITERATION_END,
  SIMULATION_END
};

/**
 * @brief Context data supplied to hooks during lifecycle notifications.
 */
struct IterationContext {
  uint32_t iteration{0};
  uint32_t max_iterations{0};
  double dt{0.0};
  double current_time{0.0};
};

/**
 * @brief Abstract interface for simulation hooks / observers.
 */
class ISimulationHook {
public:
  virtual ~ISimulationHook() = default;

  /**
   * @brief Invoked when a simulation lifecycle event occurs.
   *
   * @param event The event being fired
   * @param ctx Execution context (iteration, dt, sim_time)
   * @param state Active simulation state (read/write access)
   */
  virtual void onEvent(SimulationEvent event, const IterationContext &ctx,
                       SimulationState &state) = 0;
};

} // namespace poet

#endif // POET_CORE_ISIMULATION_HOOK_HPP_
