#ifndef POET_CHEMISTRY_AI_SURROGATE_HOOK_HPP_
#define POET_CHEMISTRY_AI_SURROGATE_HOOK_HPP_

#include "Core/ISimulationHook.hpp"

#include <functional>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Simulation hook for AI surrogate prediction and incremental training.
 *
 * Runs during PRE_CHEMISTRY to predict chemical equilibria for faster convergence,
 * and POST_CHEMISTRY to execute online training.
 */
class AiSurrogateHook : public ISimulationHook {
public:
  using PredictFunction = std::function<std::vector<int>(
      SimulationState &state, const std::vector<std::string> &species)>;
  using TrainFunction = std::function<void(
      SimulationState &state, const std::vector<std::string> &species)>;

  explicit AiSurrogateHook(bool enabled = false,
                           std::vector<std::string> species = {});

  void setEnabled(bool enabled) { enabled_ = enabled; }
  bool isEnabled() const { return enabled_; }

  void setSpecies(const std::vector<std::string> &species) { species_ = species; }
  const std::vector<std::string> &getSpecies() const { return species_; }

  void setPredictFunction(PredictFunction fn) { predict_fn_ = std::move(fn); }
  void setTrainFunction(TrainFunction fn) { train_fn_ = std::move(fn); }

  const std::vector<int> &getLastValidityVector() const {
    return last_validity_;
  }

  void onEvent(SimulationEvent event, const IterationContext &ctx,
               SimulationState &state) override;

private:
  bool enabled_{false};
  std::vector<std::string> species_;
  PredictFunction predict_fn_;
  TrainFunction train_fn_;
  std::vector<int> last_validity_;
};

} // namespace poet

#endif // POET_CHEMISTRY_AI_SURROGATE_HOOK_HPP_
