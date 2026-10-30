#include "InterpolationEngine.hpp"

#include <algorithm>
#include <cmath>

namespace poet {

std::vector<double> InterpolationEngine::inverseDistanceWeighting(
    const std::vector<Mapping> &mapping, const std::vector<double> &from,
    const std::vector<std::vector<double>> &input,
    const std::vector<std::vector<double>> &output) {
  std::vector<double> results = from;
  const std::uint32_t data_set_n = static_cast<std::uint32_t>(input.size());
  if (data_set_n == 0 || mapping.empty()) {
    return results;
  }

  std::vector<std::vector<double>> rescaled(
      mapping.size(), std::vector<double>(data_set_n + 1));
  std::vector<double> weights(data_set_n);

  for (std::uint32_t k = 0; k < mapping.size(); k++) {
    const auto input_idx = mapping[k].input_idx;
    const auto prop_idx = mapping[k].prop_idx;

    for (std::uint32_t point_i = 0; point_i < data_set_n; point_i++) {
      rescaled[k][point_i] = (input_idx < input[point_i].size())
                                 ? input[point_i][input_idx]
                                 : 0.0;
    }
    rescaled[k][data_set_n] = (prop_idx < from.size()) ? from[prop_idx] : 0.0;

    const double min =
        *std::min_element(rescaled[k].begin(), rescaled[k].end());
    const double max =
        *std::max_element(rescaled[k].begin(), rescaled[k].end());

    for (std::uint32_t point_i = 0; point_i < data_set_n; point_i++) {
      rescaled[k][point_i] =
          ((max - min) != 0.0
               ? (rescaled[k][point_i] - min) / (max - min)
               : 0.0);
    }
    rescaled[k][data_set_n] =
        ((max - min) != 0.0 ? (rescaled[k][data_set_n] - min) / (max - min)
                            : 0.0);
  }

  double inv_sum = 0.0;
  for (std::uint32_t point_i = 0; point_i < data_set_n; point_i++) {
    double distance = 0.0;
    for (std::uint32_t k = 0; k < mapping.size(); k++) {
      distance += std::pow(
          rescaled[k][point_i] - rescaled[k][data_set_n], 2);
    }
    weights[point_i] = distance != 0.0 ? 1.0 / std::sqrt(distance) : 0.0;
    inv_sum += weights[point_i];
  }

  for (std::uint32_t k = 0; k < mapping.size(); k++) {
    const auto prop_idx = mapping[k].prop_idx;
    if (prop_idx >= results.size()) {
      continue;
    }
    double key_delta = 0.0;
    for (std::uint32_t j = 0; j < data_set_n; j++) {
      if (prop_idx < output[j].size()) {
        key_delta += weights[j] * output[j][prop_idx];
      }
    }
    if (inv_sum != 0.0) {
      key_delta /= inv_sum;
    }
    results[prop_idx] = from[prop_idx] + key_delta;
  }

  return results;
}

std::vector<double> InterpolationEngine::inverseDistanceWeighting(
    const std::vector<std::int32_t> &to_calc, const std::vector<double> &from,
    const std::vector<std::vector<double>> &input,
    const std::vector<std::vector<double>> &output) {
  std::vector<Mapping> mapping;
  mapping.reserve(to_calc.size());
  for (std::uint32_t i = 0; i < to_calc.size(); ++i) {
    if (to_calc[i] >= 0) {
      mapping.push_back({i, static_cast<std::uint32_t>(to_calc[i])});
    }
  }
  return inverseDistanceWeighting(mapping, from, input, output);
}

} // namespace poet

