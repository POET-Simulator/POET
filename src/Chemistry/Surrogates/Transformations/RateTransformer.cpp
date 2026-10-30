#include "RateTransformer.hpp"

#include <algorithm>

namespace poet {

RateTransformer::RateTransformer(std::vector<std::int32_t> key_indices,
                                 uint32_t data_count, bool with_interp)
    : key_indices_(std::move(key_indices)),
      data_count_(data_count),
      with_interp_(with_interp) {}

uint32_t RateTransformer::getStorageSize() const {
  const auto prefix_size = static_cast<uint32_t>(key_indices_.size());
  return data_count_ + (with_interp_ ? prefix_size : 0u);
}

std::vector<double> RateTransformer::transformForStorage(
    const std::vector<double> &initial,
    const std::vector<double> &equilibrated) const {
  if (!with_interp_) {
    return equilibrated;
  }

  const auto prefix_size = key_indices_.size();
  std::vector<double> output(prefix_size + data_count_);

  const auto copy_count = std::min(static_cast<std::size_t>(data_count_),
                                   equilibrated.size());
  std::copy(equilibrated.begin(), equilibrated.begin() + copy_count,
            output.begin() + prefix_size);

  for (std::size_t i = 0; i < prefix_size; i++) {
    const auto data_elem_i = key_indices_[i];
    if (data_elem_i >= 0 &&
        static_cast<std::size_t>(data_elem_i) < initial.size() &&
        (prefix_size + data_elem_i) < output.size()) {
      output[i] = initial[data_elem_i];
      output[prefix_size + data_elem_i] -= initial[data_elem_i];
    }
  }

  return output;
}

std::vector<double> RateTransformer::transformFromStorage(
    const std::vector<double> &stored_data,
    const std::vector<double> &initial) const {
  if (!with_interp_) {
    return stored_data;
  }

  const auto prefix_size = key_indices_.size();
  std::vector<double> output(initial);

  for (std::size_t i = 0; i < prefix_size; i++) {
    const auto data_elem_i = key_indices_[i];
    if (data_elem_i >= 0 &&
        static_cast<std::size_t>(data_elem_i) < output.size() &&
        i < stored_data.size()) {
      output[data_elem_i] += stored_data[i];
    }
  }

  return output;
}

} // namespace poet

