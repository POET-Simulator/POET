#ifndef POET_CORE_SIMULATION_STATE_HPP_
#define POET_CORE_SIMULATION_STATE_HPP_

#include "DataStructures/Field.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Central container holding transport and chemistry fields.
 *
 * Provides safe, validated synchronization routines between physical transport
 * and chemical reaction state, eliminating direct cross-dependencies between modules.
 */
class SimulationState {
public:
  /**
   * @brief Construct a new SimulationState object
   *
   * @param transport_field Initial field for physical transport (e.g., diffusion)
   * @param chemistry_field Initial field for chemistry (e.g., Phreeqc)
   *
   * @throws std::invalid_argument If cell counts of both fields do not match.
   */
  SimulationState(Field transport_field, Field chemistry_field);

  /// @brief Read-only access to transport field
  const Field &getTransportField() const { return transport_field_; }

  /// @brief Mutable access to transport field
  Field &getTransportField() { return transport_field_; }

  /// @brief Read-only access to chemistry field
  const Field &getChemistryField() const { return chemistry_field_; }

  /// @brief Mutable access to chemistry field
  Field &getChemistryField() { return chemistry_field_; }

  /// @brief Number of grid cells
  std::uint32_t getCellCount() const { return transport_field_.GetRequestedVecSize(); }

  /**
   * @brief Synchronize matching species from transport to chemistry.
   *
   * Columns present in both fields are updated in chemistry with values from transport.
   * Species exclusive to chemistry remain untouched.
   */
  void syncTransportToChemistry();

  /**
   * @brief Synchronize matching species from chemistry to transport.
   *
   * Columns present in both fields are updated in transport with values from chemistry.
   */
  void syncChemistryToTransport();

  /**
   * @brief Selectively update a list of species in chemistry from a source field.
   *
   * Typically used to write surrogate predictions back into the chemistry state.
   *
   * @param species List of species names to copy
   * @param source Source field containing updated values
   *
   * @throws std::invalid_argument If source field dimensions do not match or a requested species is missing.
   */
  void updateSpecies(const std::vector<std::string> &species, const Field &source);

  /**
   * @brief Check if a property/species exists in the transport field.
   */
  bool hasTransportSpecies(const std::string &name) const;

  /**
   * @brief Check if a property/species exists in the chemistry field.
   */
  bool hasChemistrySpecies(const std::string &name) const;

private:
  Field transport_field_;
  Field chemistry_field_;
};

} // namespace poet

#endif // POET_CORE_SIMULATION_STATE_HPP_
