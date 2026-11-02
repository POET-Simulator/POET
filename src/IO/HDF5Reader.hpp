#pragma once

#include "DataStructures/Field.hpp"
#include "Init/InitialList.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace poet {

struct SimulationInitData {
  uint8_t dim{2};
  uint32_t n_rows{0};
  uint32_t n_cols{0};
  double s_x{0.0};
  double s_y{0.0};
  std::vector<uint32_t> constant_cells;
  std::vector<double> porosity;

  Field initial_grid;
  InitialList::DiffusionInit diffusion_init;
  InitialList::ChemistryInit chemistry_init;

  std::vector<double> timesteps;
  uint32_t work_package_size{100};
  uint32_t output_interval{0};
};

class HDF5Reader {
public:
  static SimulationInitData readInitFile(const std::string &filePath);
};

} // namespace poet
