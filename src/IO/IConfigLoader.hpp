#ifndef POET_IO_ICONFIG_LOADER_HPP_
#define POET_IO_ICONFIG_LOADER_HPP_

#include "SimulationConfig.hpp"

#include <string>

namespace poet {

/**
 * @brief Abstract interface for loading POET simulation configurations.
 *
 * Can be implemented by RInsideConfigLoader (.qs2/.rds/.R) or native loaders (YAML/JSON/HDF5).
 */
class IConfigLoader {
public:
  virtual ~IConfigLoader() = default;

  /**
   * @brief Load configuration from file/path.
   *
   * @param source Path to the configuration source
   * @return SimulationConfig Parsed configuration
   */
  virtual SimulationConfig load(const std::string &source) = 0;
};

} // namespace poet

#endif // POET_IO_ICONFIG_LOADER_HPP_
