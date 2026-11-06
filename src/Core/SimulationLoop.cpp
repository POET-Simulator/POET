#include "SimulationLoop.hpp"

namespace poet {

void SimulationLoop::registerHook(SimulationEvent event,
                                  std::shared_ptr<ISimulationHook> hook) {
  if (hook) {
    hooks_[event].push_back(hook);
  }
}

void SimulationLoop::registerHook(std::shared_ptr<ISimulationHook> hook) {
  if (!hook) {
    return;
  }
  static const SimulationEvent all_events[] = {
      SimulationEvent::SIMULATION_START, SimulationEvent::ITERATION_START,
      SimulationEvent::PRE_TRANSPORT,    SimulationEvent::POST_TRANSPORT,
      SimulationEvent::PRE_CHEMISTRY,    SimulationEvent::POST_CHEMISTRY,
      SimulationEvent::ITERATION_END,    SimulationEvent::SIMULATION_END};

  for (auto ev : all_events) {
    hooks_[ev].push_back(hook);
  }
}

void SimulationLoop::notify(SimulationEvent event, const IterationContext &ctx,
                            SimulationState &state) {
  auto it = hooks_.find(event);
  if (it != hooks_.end()) {
    for (auto &hook : it->second) {
      if (hook) {
        hook->onEvent(event, ctx, state);
      }
    }
  }
}

void SimulationLoop::run(const std::vector<double> &timesteps,
                         SimulationState &state, uint32_t start_iter,
                         double initial_sim_time) {
  const uint32_t max_iterations = static_cast<uint32_t>(timesteps.size());
  double sim_time = initial_sim_time;

  IterationContext global_ctx{start_iter > 1 ? start_iter - 1 : 0,
                              max_iterations, 0.0, sim_time};
  notify(SimulationEvent::SIMULATION_START, global_ctx, state);

  for (uint32_t iter = start_iter; iter <= max_iterations; ++iter) {
    const double dt = timesteps[iter - 1];

    IterationContext ctx{iter, max_iterations, dt, sim_time};

    notify(SimulationEvent::ITERATION_START, ctx, state);

    // 1. Physical transport phase
    notify(SimulationEvent::PRE_TRANSPORT, ctx, state);
    if (transport_step_) {
      transport_step_(dt, state);
    }
    notify(SimulationEvent::POST_TRANSPORT, ctx, state);

    // 2. Chemical reaction phase
    notify(SimulationEvent::PRE_CHEMISTRY, ctx, state);
    if (chemistry_step_) {
      chemistry_step_(dt, state);
    }
    notify(SimulationEvent::POST_CHEMISTRY, ctx, state);

    // Advance total simulation time
    sim_time += dt;
    ctx.current_time = sim_time;

    // 3. Iteration end (I/O, checkpoints, diagnostics)
    notify(SimulationEvent::ITERATION_END, ctx, state);
  }

  global_ctx.current_time = sim_time;
  global_ctx.iteration = max_iterations;
  notify(SimulationEvent::SIMULATION_END, global_ctx, state);
}

} // namespace poet
