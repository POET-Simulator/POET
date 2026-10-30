#include "WorkDispatcher.hpp"

#include <algorithm>
#include <cstddef>
#include <numeric>

namespace poet {

WorkDispatcher::WorkDispatcher(uint32_t default_wp_size, MPI_Comm comm)
    : default_wp_size_(default_wp_size), comm_(comm) {}

std::vector<uint32_t>
WorkDispatcher::calculatePackageSizes(uint32_t total_cells,
                                      uint32_t target_wp_size, bool balance) {
  if (total_cells == 0) {
    return {};
  }
  if (target_wp_size == 0 || target_wp_size >= total_cells) {
    return {total_cells};
  }

  uint32_t num_pkgs = total_cells / target_wp_size;
  uint32_t remainder = total_cells % target_wp_size;

  if (!balance) {
    std::vector<uint32_t> sizes(num_pkgs, target_wp_size);
    if (remainder > 0) {
      sizes.push_back(remainder);
    }
    return sizes;
  }

  uint32_t n_packages = num_pkgs + (remainder > 0 ? 1 : 0);
  uint32_t base_size = total_cells / n_packages;
  uint32_t extra = total_cells % n_packages;

  std::vector<uint32_t> sizes(n_packages, base_size);
  for (uint32_t i = 0; i < extra; ++i) {
    sizes[i] += 1;
  }
  return sizes;
}

std::vector<double>
WorkDispatcher::shuffleField(const std::vector<double> &in_field,
                             uint32_t size_per_prop, uint32_t prop_count,
                             uint32_t wp_count) {
  if (in_field.empty() || wp_count == 0) {
    return in_field;
  }

  std::vector<double> out_buffer(in_field.size());
  uint32_t write_i = 0;
  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      for (uint32_t k = 0; k < prop_count; k++) {
        out_buffer[(write_i * prop_count) + k] =
            in_field[(k * size_per_prop) + j];
      }
      write_i++;
    }
  }
  return out_buffer;
}

void WorkDispatcher::unshuffleField(const std::vector<double> &in_buffer,
                                    uint32_t size_per_prop, uint32_t prop_count,
                                    uint32_t wp_count,
                                    std::vector<double> &out_field) {
  if (in_buffer.empty() || wp_count == 0) {
    out_field = in_buffer;
    return;
  }

  out_field.resize(in_buffer.size());
  uint32_t read_i = 0;

  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      for (uint32_t k = 0; k < prop_count; k++) {
        out_field[(k * size_per_prop) + j] =
            in_buffer[(read_i * prop_count) + k];
      }
      read_i++;
    }
  }
}

std::vector<int>
WorkDispatcher::shuffleVector(const std::vector<int> &in_vector,
                              uint32_t size_per_prop, uint32_t wp_count) {
  if (in_vector.empty() || wp_count == 0) {
    return in_vector;
  }

  std::vector<int> out_buffer(in_vector.size());
  uint32_t write_i = 0;
  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      out_buffer[write_i] = in_vector[j];
      write_i++;
    }
  }
  return out_buffer;
}

void WorkDispatcher::unshuffleVector(const std::vector<int> &in_buffer,
                                     uint32_t size_per_prop, uint32_t wp_count,
                                     std::vector<int> &out_vector) {
  if (in_buffer.empty() || wp_count == 0) {
    out_vector = in_buffer;
    return;
  }

  out_vector.resize(in_buffer.size());
  uint32_t read_i = 0;
  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      out_vector[j] = in_buffer[read_i];
      read_i++;
    }
  }
}

std::vector<double>
WorkDispatcher::packBuffer(const double *cell_data, uint32_t cell_count,
                           uint32_t prop_count,
                           const WorkPackageMetadata &meta) {
  const uint32_t data_len = cell_count * prop_count;
  std::vector<double> buffer(data_len + BUFFER_OFFSET);

  if (cell_data != nullptr && data_len > 0) {
    std::copy(cell_data, cell_data + data_len, buffer.begin());
  }

  buffer[data_len] = static_cast<double>(meta.wp_size);
  buffer[data_len + 1] = static_cast<double>(meta.iteration);
  buffer[data_len + 2] = meta.dt;
  buffer[data_len + 3] = meta.sim_time;
  buffer[data_len + 4] = static_cast<double>(meta.start_index);

  return buffer;
}

bool WorkDispatcher::unpackBuffer(const std::vector<double> &buffer,
                                  uint32_t prop_count,
                                  std::vector<std::vector<double>> &out_cells,
                                  WorkPackageMetadata &out_meta) {
  if (buffer.size() < BUFFER_OFFSET || prop_count == 0) {
    return false;
  }

  const uint32_t data_len = buffer.size() - BUFFER_OFFSET;
  const uint32_t cell_count = data_len / prop_count;

  if (data_len % prop_count != 0) {
    return false;
  }

  out_meta.wp_size = static_cast<uint32_t>(buffer[data_len]);
  out_meta.iteration = static_cast<uint32_t>(buffer[data_len + 1]);
  out_meta.dt = buffer[data_len + 2];
  out_meta.sim_time = buffer[data_len + 3];
  out_meta.start_index = static_cast<uint32_t>(buffer[data_len + 4]);

  out_cells.resize(cell_count);
  for (uint32_t i = 0; i < cell_count; ++i) {
    out_cells[i].assign(buffer.begin() + i * prop_count,
                        buffer.begin() + (i + 1) * prop_count);
  }

  return true;
}

} // namespace poet
