#ifndef POET_SURROGATES_RATE_TRANSFORMER_HPP_
#define POET_SURROGATES_RATE_TRANSFORMER_HPP_

/**
 * @file RateTransformer.hpp
 * @brief Concentration and reaction rate delta transformations for surrogate storage.
 * @author POET Development Team
 * @date 2026
 */

#include <cstdint>
#include <vector>

namespace poet {

/**
 * @class RateTransformer
 * @brief Handles transformations between raw chemical concentrations and DHT storage layouts.
 */
class RateTransformer {
public:
  /**
   * @brief Construct a new RateTransformer.
   *
   * @param key_indices Mapping of key species to cell indices.
   * @param data_count Total count of chemical components in cell state.
   * @param with_interp Whether interpolation prefix layout is active.
   */
  RateTransformer(std::vector<std::int32_t> key_indices, uint32_t data_count,
                  bool with_interp = false);

  /**
   * @brief Transform simulated equilibrium concentrations into storage format.
   *
   * @param initial Cell concentrations before chemical reactions.
   * @param equilibrated Equilibrium concentrations computed by Phreeqc.
   * @return std::vector<double> Data buffer formatted for DHT storage.
   */
  std::vector<double> transformForStorage(
      const std::vector<double> &initial,
      const std::vector<double> &equilibrated) const;

  /**
   * @brief Reconstruct equilibrium concentrations from stored DHT buffer.
   *
   * @param stored_data Data buffer retrieved from DHT.
   * @param initial Initial cell concentrations before reaction.
   * @return std::vector<double> Reconstructed equilibrium concentrations.
   */
  std::vector<double> transformFromStorage(
      const std::vector<double> &stored_data,
      const std::vector<double> &initial) const;

  /**
   * @brief Get the required storage buffer size in doubles per entry.
   */
  uint32_t getStorageSize() const;

  /**
   * @brief Check whether interpolation mode layout is enabled.
   */
  bool isInterpolationEnabled() const { return with_interp_; }

private:
  std::vector<std::int32_t> key_indices_;
  uint32_t data_count_;
  bool with_interp_;
};

} // namespace poet

#endif // POET_SURROGATES_RATE_TRANSFORMER_HPP_

