#include "HDF5Reader.hpp"

#include <highfive/highfive.hpp>
#include <iostream>
#include <stdexcept>
#include <tug/Boundary.hpp>

namespace poet {

static const std::map<std::string, tug::BC_SIDE> tug_side_map = {
    {"N", tug::BC_SIDE_TOP},
    {"S", tug::BC_SIDE_BOTTOM},
    {"W", tug::BC_SIDE_LEFT},
    {"E", tug::BC_SIDE_RIGHT}};

SimulationInitData HDF5Reader::readInitFile(const std::string &filePath) {
  SimulationInitData data;
  HighFive::File file(filePath, HighFive::File::ReadOnly);

  // 1. /Grid
  if (!file.exist("/Grid")) {
    throw std::runtime_error("HDF5 file missing /Grid group: " + filePath);
  }

  auto gridGroup = file.getGroup("/Grid");
  if (gridGroup.exist("Dimensionality")) {
    int dim_val = 0;
    gridGroup.getDataSet("Dimensionality").read(dim_val);
    data.dim = static_cast<uint8_t>(dim_val);
  }

  std::vector<uint32_t> cells;
  gridGroup.getDataSet("Cells").read(cells);
  if (cells.size() >= 2) {
    data.n_rows = cells[0];
    data.n_cols = cells[1];
  } else if (cells.size() == 1) {
    data.n_rows = cells[0];
    data.n_cols = 1;
  } else {
    throw std::runtime_error("Invalid Grid/Cells dimension in " + filePath);
  }

  std::vector<double> size;
  gridGroup.getDataSet("Size").read(size);
  if (size.size() >= 2) {
    data.s_y = size[0];
    data.s_x = size[1];
  } else if (size.size() == 1) {
    data.s_x = size[0];
    data.s_y = 1.0;
  }

  if (gridGroup.exist("ConstantCells")) {
    gridGroup.getDataSet("ConstantCells").read(data.constant_cells);
  }

  const uint32_t total_cells = data.n_rows * data.n_cols;

  if (gridGroup.exist("Porosity/Data")) {
    auto dset = gridGroup.getDataSet("Porosity/Data");
    auto dspace = dset.getSpace();
    auto dims = dspace.getDimensions();
    if (dims.empty() || (dims.size() == 1 && dims[0] == 1)) {
      double p_val = 1.0;
      dset.read(p_val);
      data.porosity.assign(total_cells, p_val);
    } else {
      dset.read(data.porosity);
    }
  } else {
    data.porosity.assign(total_cells, 1.0);
  }

  // 2. /PhreeqcMatrix
  std::vector<std::string> pqc_names;
  std::vector<std::vector<double>> pqc_data;

  if (file.exist("/PhreeqcMatrix")) {
    auto pqcGroup = file.getGroup("/PhreeqcMatrix");
    if (pqcGroup.exist("Names")) {
      pqcGroup.getDataSet("Names").read(pqc_names);
    }
    if (pqcGroup.exist("Data")) {
      auto dset = pqcGroup.getDataSet("Data");
      auto dims = dset.getSpace().getDimensions();
      if (dims.size() == 2) {
        dset.read(pqc_data);
      }
    }
  }

  // 3. /Chemistry
  if (!file.exist("/Chemistry")) {
    throw std::runtime_error("HDF5 file missing /Chemistry group: " + filePath);
  }

  auto chemGroup = file.getGroup("/Chemistry");
  chemGroup.getDataSet("Database").read(data.chemistry_init.database);
  chemGroup.getDataSet("Input").read(data.chemistry_init.pqc_script);
  chemGroup.getDataSet("PhreeqcIDs").read(data.chemistry_init.pqc_ids);

  if (chemGroup.exist("Options/H0O0")) {
    chemGroup.getDataSet("Options/H0O0").read(data.chemistry_init.with_h0_o0);
  } else {
    data.chemistry_init.with_h0_o0 = false;
  }

  if (chemGroup.exist("Options/WithRedox")) {
    chemGroup.getDataSet("Options/WithRedox").read(data.chemistry_init.with_redox);
  } else {
    data.chemistry_init.with_redox = false;
  }

  data.chemistry_init.total_grid_cells = total_cells;

  if (chemGroup.exist("dht_species")) {
    std::vector<std::string> dht_names;
    std::vector<uint32_t> dht_digits;
    chemGroup.getDataSet("dht_species/Names").read(dht_names);
    chemGroup.getDataSet("dht_species/Digits").read(dht_digits);
    data.chemistry_init.dht_species = NamedVector<uint32_t>(dht_names, dht_digits);
  }

  if (chemGroup.exist("pht_species")) {
    std::vector<std::string> pht_names;
    std::vector<uint32_t> pht_digits;
    chemGroup.getDataSet("pht_species/Names").read(pht_names);
    chemGroup.getDataSet("pht_species/Digits").read(pht_digits);
    data.chemistry_init.interp_species = NamedVector<uint32_t>(pht_names, pht_digits);
  }

  // Helper lambda to lookup concentration from PhreeqcMatrix
  auto lookup_pqc = [&](int pqc_id, const std::string &species) -> double {
    int id_idx = -1;
    for (size_t i = 0; i < data.chemistry_init.pqc_ids.size(); ++i) {
      if (data.chemistry_init.pqc_ids[i] == pqc_id) {
        id_idx = static_cast<int>(i);
        break;
      }
    }
    int spec_idx = -1;
    for (size_t i = 0; i < pqc_names.size(); ++i) {
      if (pqc_names[i] == species) {
        spec_idx = static_cast<int>(i);
        break;
      }
    }
    if (id_idx < 0 || spec_idx < 0 || pqc_data.empty()) {
      return 0.0;
    }
    // Check orientation: if pqc_data has pqc_names.size() rows
    if (pqc_data.size() == pqc_names.size()) {
      return pqc_data[spec_idx][id_idx];
    } else if (pqc_data.size() == data.chemistry_init.pqc_ids.size()) {
      return pqc_data[id_idx][spec_idx];
    }
    return 0.0;
  };

  // 4. /InitialConditions
  if (!file.exist("/InitialConditions")) {
    throw std::runtime_error("HDF5 file missing /InitialConditions group: " + filePath);
  }

  auto initGroup = file.getGroup("/InitialConditions");
  std::vector<std::string> init_names;
  initGroup.getDataSet("Names").read(init_names);

  auto initDataSet = initGroup.getDataSet("Data");
  auto initDims = initDataSet.getSpace().getDimensions();

  std::vector<std::vector<double>> init_cols;
  if (initDims.size() == 2) {
    std::vector<std::vector<double>> raw_init;
    initDataSet.read(raw_init);
    if (raw_init.size() == init_names.size()) {
      init_cols = std::move(raw_init);
    } else if (raw_init.size() == total_cells && !raw_init.empty()) {
      // Transpose from [cells, names] to [names, cells]
      init_cols.resize(init_names.size(), std::vector<double>(total_cells));
      for (size_t c = 0; c < total_cells; ++c) {
        for (size_t s = 0; s < init_names.size(); ++s) {
          init_cols[s][c] = raw_init[c][s];
        }
      }
    }
  } else {
    throw std::runtime_error("Unexpected dimensions for /InitialConditions/Data");
  }

  data.initial_grid = Field(total_cells, init_cols, init_names);

  // 5. /Diffusion
  if (!file.exist("/Diffusion")) {
    throw std::runtime_error("HDF5 file missing /Diffusion group: " + filePath);
  }

  auto diffGroup = file.getGroup("/Diffusion");
  diffGroup.getDataSet("Names").read(data.diffusion_init.transport_names);

  data.diffusion_init.dim = data.dim;
  data.diffusion_init.n_rows = data.n_rows;
  data.diffusion_init.n_cols = data.n_cols;
  data.diffusion_init.s_x = data.s_x;
  data.diffusion_init.s_y = data.s_y;
  data.diffusion_init.constant_cells = data.constant_cells;

  // Diffusion Alpha
  auto read_alpha = [&](const std::string &axis_name) -> std::vector<double> {
    std::string path = "Alpha/" + axis_name;
    if (diffGroup.exist(path)) {
      auto dset = diffGroup.getDataSet(path);
      auto dims = dset.getSpace().getDimensions();
      if (dims.empty() || (dims.size() == 1 && dims[0] == 1)) {
        double val = 0.0;
        dset.read(val);
        return std::vector<double>(total_cells, val);
      } else {
        std::vector<double> vec;
        dset.read(vec);
        return vec;
      }
    }
    return std::vector<double>(total_cells, 0.0);
  };

  std::vector<double> alpha_x_vec = read_alpha("x");
  std::vector<double> alpha_y_vec = read_alpha("y");

  std::vector<std::vector<double>> alpha_x_cols(data.diffusion_init.transport_names.size(), alpha_x_vec);
  std::vector<std::vector<double>> alpha_y_cols(data.diffusion_init.transport_names.size(), alpha_y_vec);

  data.diffusion_init.alpha_x = Field(total_cells, alpha_x_cols, data.diffusion_init.transport_names);
  data.diffusion_init.alpha_y = Field(total_cells, alpha_y_cols, data.diffusion_init.transport_names);

  // Boundaries
  for (const auto &t_name : data.diffusion_init.transport_names) {
    tug::Boundary<TugType> bc(data.n_rows, data.n_cols);

    if (diffGroup.exist("Boundaries")) {
      auto boundGroup = diffGroup.getGroup("Boundaries");
      for (const auto &[side_str, bc_side] : tug_side_map) {
        if (boundGroup.exist(side_str)) {
          auto sideDSet = boundGroup.getDataSet(side_str);
          auto dims = sideDSet.getSpace().getDimensions();
          if (dims.size() == 2 && dims[1] >= 3) {
            std::vector<std::vector<int>> bound_rows;
            sideDSet.read(bound_rows);
            for (const auto &row : bound_rows) {
              uint32_t ind_bound = static_cast<uint32_t>(row[0]);
              // convert 1-based indexing if necessary
              if (ind_bound >= (bc_side == tug::BC_SIDE_TOP || bc_side == tug::BC_SIDE_BOTTOM ? data.n_cols : data.n_rows)) {
                if (ind_bound > 0) ind_bound -= 1;
              }
              int pqc_id = row[2];
              double conc = lookup_pqc(pqc_id, t_name);
              bc.setBoundaryElementConstant(bc_side, ind_bound, conc);
            }
          }
        }
      }
    }

    data.diffusion_init.boundaries[t_name] = bc.serialize();
  }

  // 6. /Simulation (optional)
  if (file.exist("/Simulation")) {
    auto simGroup = file.getGroup("/Simulation");
    if (simGroup.exist("Timesteps")) {
      simGroup.getDataSet("Timesteps").read(data.timesteps);
    }
    if (simGroup.exist("WorkPackageSize")) {
      simGroup.getDataSet("WorkPackageSize").read(data.work_package_size);
    }
    if (simGroup.exist("OutputInterval")) {
      simGroup.getDataSet("OutputInterval").read(data.output_interval);
    }
  }

  return data;
}

} // namespace poet
