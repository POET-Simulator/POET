#ifndef POET_IO_SIMULATION_CONFIG_HPP_
#define POET_IO_SIMULATION_CONFIG_HPP_

#include "DataStructures/Field.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace poet {

/**
 * @brief Pure C++ domain configuration model for a POET simulation run.
 */
struct SimulationConfig {
  std::string out_dir;
  std::string out_ext{"qs2"};
  uint32_t work_package_size{100};
  std::vector<double> timesteps;
  Field initial_grid;

  // Surrogate flags & settings
  bool use_dht{false};
  uint32_t dht_size{0};
  int dht_snaps{0};

  bool use_interp{false};
  uint32_t interp_size{0};
  uint32_t interp_min_entries{0};
  uint32_t interp_bucket_entries{0};

  bool use_ai_surrogate{false};

  /**
   * @brief Validates configuration sanity.
   *
   * @throws std::invalid_argument On invalid values.
   */
  void validate() const {
    if (timesteps.empty()) {
      throw std::invalid_argument("SimulationConfig: Timesteps list cannot be empty.");
    }
    for (double dt : timesteps) {
      if (dt <= 0.0) {
        throw std::invalid_argument("SimulationConfig: Timestep must be positive, found: " +
                                    std::to_string(dt));
      }
    }
    if (work_package_size == 0) {
      throw std::invalid_argument("SimulationConfig: Work package size must be > 0.");
    }
    if (initial_grid.cols() == 0 || initial_grid.GetRequestedVecSize() == 0) {
      throw std::invalid_argument("SimulationConfig: Initial grid must contain at least one column and cell.");
    }
  }
};

} // namespace poet

#endif // POET_IO_SIMULATION_CONFIG_HPP_
