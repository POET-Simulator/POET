#include "InterpolationEngine.hpp"

#include <algorithm>
#include <cmath>

namespace poet {

std::vector<double> InterpolationEngine::inverseDistanceWeighting(
    const std::vector<std::int32_t> &to_calc, const std::vector<double> &from,
    const std::vector<std::vector<double>> &input,
    const std::vector<std::vector<double>> &output) {
  std::vector<double> results = from;
  const std::uint32_t data_set_n = static_cast<std::uint32_t>(input.size());
  if (data_set_n == 0 || to_calc.empty()) {
    return results;
  }

  std::vector<std::vector<double>> rescaled(
      to_calc.size(), std::vector<double>(data_set_n + 1));
  std::vector<double> weights(data_set_n);

  for (std::uint32_t key_comp_i = 0; key_comp_i < to_calc.size();
       key_comp_i++) {
    const auto output_comp_i = to_calc[key_comp_i];

    for (std::uint32_t point_i = 0; point_i < data_set_n; point_i++) {
      rescaled[key_comp_i][point_i] = input[point_i][key_comp_i];
    }
    rescaled[key_comp_i][data_set_n] = from[output_comp_i];

    const double min = *std::min_element(rescaled[key_comp_i].begin(),
                                         rescaled[key_comp_i].end());
    const double max = *std::max_element(rescaled[key_comp_i].begin(),
                                         rescaled[key_comp_i].end());

    for (std::uint32_t point_i = 0; point_i < data_set_n; point_i++) {
      rescaled[key_comp_i][point_i] =
          ((max - min) != 0.0
               ? (rescaled[key_comp_i][point_i] - min) / (max - min)
               : 0.0);
    }
    rescaled[key_comp_i][data_set_n] =
        ((max - min) != 0.0 ? (from[output_comp_i] - min) / (max - min) : 0.0);
  }

  double inv_sum = 0.0;
  for (std::uint32_t point_i = 0; point_i < data_set_n; point_i++) {
    double distance = 0.0;
    for (std::uint32_t key_comp_i = 0; key_comp_i < to_calc.size();
         key_comp_i++) {
      distance += std::pow(
          rescaled[key_comp_i][point_i] - rescaled[key_comp_i][data_set_n], 2);
    }
    weights[point_i] = distance != 0.0 ? 1.0 / std::sqrt(distance) : 0.0;
    inv_sum += weights[point_i];
  }

  for (std::uint32_t key_comp_i = 0; key_comp_i < to_calc.size();
       key_comp_i++) {
    const auto output_comp_i = to_calc[key_comp_i];
    double key_delta = 0.0;
    for (std::uint32_t j = 0; j < data_set_n; j++) {
      key_delta += weights[j] * output[j][output_comp_i];
    }
    if (inv_sum != 0.0) {
      key_delta /= inv_sum;
    }
    results[output_comp_i] = from[output_comp_i] + key_delta;
  }

  return results;
}

} // namespace poet

