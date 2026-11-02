#include "AiSurrogateHook.hpp"

namespace poet {

AiSurrogateHook::AiSurrogateHook(bool enabled, std::vector<std::string> species)
    : enabled_(enabled), species_(std::move(species)) {}

void AiSurrogateHook::onEvent(SimulationEvent event,
                              const IterationContext &ctx,
                              SimulationState &state) {
  if (!enabled_) {
    return;
  }

  if (event == SimulationEvent::PRE_CHEMISTRY) {
    if (predict_fn_) {
      last_validity_ = predict_fn_(state, species_);
    }
  } else if (event == SimulationEvent::POST_CHEMISTRY) {
    if (train_fn_) {
      train_fn_(state, species_);
    }
  }
}

} // namespace poet
