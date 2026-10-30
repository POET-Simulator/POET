#ifndef POET_SURROGATES_INTERPOLATION_ENGINE_HPP_
#define POET_SURROGATES_INTERPOLATION_ENGINE_HPP_

/**
 * @file InterpolationEngine.hpp
 * @brief Geochemical surrogate approximation using Inverse Distance Weighting (IDW).
 * @author POET Development Team
 * @date 2026
 */

#include <cstdint>
#include <vector>

namespace poet {

/**
 * @class InterpolationEngine
 * @brief Pure algorithmic engine for multi-dimensional Inverse Distance Weighting interpolation.
 */
class InterpolationEngine {
public:
  /**
   * @brief Interpolate species concentrations using Inverse Distance Weighting (IDW).
   *
   * @param to_calc Indices of species to interpolate.
   * @param from Query point input concentration vector.
   * @param input Gathering points input concentration vectors.
   * @param output Gathering points output concentration vectors.
   * @return std::vector<double> Interpolated concentrations for the query point.
   */
  static std::vector<double>
  inverseDistanceWeighting(const std::vector<std::int32_t> &to_calc,
                           const std::vector<double> &from,
                           const std::vector<std::vector<double>> &input,
                           const std::vector<std::vector<double>> &output);
};

} // namespace poet

#endif // POET_SURROGATES_INTERPOLATION_ENGINE_HPP_

