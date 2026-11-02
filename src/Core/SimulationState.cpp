#include "SimulationState.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace poet {

SimulationState::SimulationState(Field transport_field, Field chemistry_field)
    : transport_field_(std::move(transport_field)),
      chemistry_field_(std::move(chemistry_field)) {
  if (transport_field_.GetRequestedVecSize() !=
      chemistry_field_.GetRequestedVecSize()) {
    throw std::invalid_argument(
        "SimulationState: Transport field size (" +
        std::to_string(transport_field_.GetRequestedVecSize()) +
        ") does not match chemistry field size (" +
        std::to_string(chemistry_field_.GetRequestedVecSize()) + ").");
  }
}

void SimulationState::syncTransportToChemistry() {
  chemistry_field_.update(transport_field_);
}

void SimulationState::syncChemistryToTransport() {
  transport_field_.update(chemistry_field_);
}

void SimulationState::updateSpecies(const std::vector<std::string> &species,
                                    const Field &source) {
  if (source.GetRequestedVecSize() != getCellCount()) {
    throw std::invalid_argument(
        "SimulationState::updateSpecies: Source field size (" +
        std::to_string(source.GetRequestedVecSize()) +
        ") does not match state cell count (" +
        std::to_string(getCellCount()) + ").");
  }

  const auto source_props = source.GetProps();
  for (const auto &sp : species) {
    auto it = std::find(source_props.begin(), source_props.end(), sp);
    if (it == source_props.end()) {
      throw std::invalid_argument(
          "SimulationState::updateSpecies: Species '" + sp +
          "' not found in source field.");
    }
    // Field::operator[] returns a reference to FieldColumn; copy values
    Field source_copy = source;
    chemistry_field_[sp] = source_copy[sp];
  }
}

bool SimulationState::hasTransportSpecies(const std::string &name) const {
  const auto props = transport_field_.GetProps();
  return std::find(props.begin(), props.end(), name) != props.end();
}

bool SimulationState::hasChemistrySpecies(const std::string &name) const {
  const auto props = chemistry_field_.GetProps();
  return std::find(props.begin(), props.end(), name) != props.end();
}

} // namespace poet
