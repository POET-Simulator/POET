#include "InitialList.hpp"
#include "IO/HDF5Reader.hpp"
#include <highfive/highfive.hpp>

#include <stdexcept>

namespace poet {

void InitialList::initializeFromList(const Rcpp::List &setup) {
  if (!setup.containsElementNamed(GRID_KEY)) {
    throw std::runtime_error("InitialList: Missing 'Grid' element in setup list.");
  }
  if (!setup.containsElementNamed(DIFFUSION_KEY)) {
    throw std::runtime_error("InitialList: Missing 'Diffusion' element in setup list.");
  }
  if (!setup.containsElementNamed(CHEMISTRY_KEY)) {
    throw std::runtime_error("InitialList: Missing 'Chemistry' element in setup list.");
  }

  // 1. Grid initialization
  GridInitResult grid_res = GridInitializer::initialize(setup[GRID_KEY]);
  this->dim_ = grid_res.dim;
  this->n_rows_ = grid_res.n_rows;
  this->n_cols_ = grid_res.n_cols;
  this->s_x_ = grid_res.s_x;
  this->s_y_ = grid_res.s_y;
  this->constant_cells_ = grid_res.constant_cells;
  this->porosity_ = grid_res.porosity;
  this->initial_grid_ = grid_res.initial_grid;
  this->database_ = grid_res.database;
  this->pqc_script_ = grid_res.pqc_script;
  this->with_h0_o0_ = grid_res.with_h0_o0;
  this->with_redox_ = grid_res.with_redox;
  this->pqc_ids_ = grid_res.pqc_ids;
  this->transport_names_ = grid_res.transport_names;

  // Extract field header (species columns without leading 'ID')
  this->field_header_ = this->initial_grid_.GetProps();
  if (!this->field_header_.empty() && this->field_header_.front() == "ID") {
    this->field_header_.erase(this->field_header_.begin());
  }

  // 2. Diffusion initialization
  if (setup.containsElementNamed(DIFFUSION_KEY)) {
    Rcpp::List diff_input = setup[DIFFUSION_KEY];
    if (diff_input.containsElementNamed("boundaries") &&
        !Rf_isNull(diff_input["boundaries"])) {
      this->raw_boundaries_ = diff_input["boundaries"];
    }
    if (diff_input.containsElementNamed("inner_boundaries") &&
        !Rf_isNull(diff_input["inner_boundaries"])) {
      this->raw_inner_boundaries_ = diff_input["inner_boundaries"];
    }
  }

  // Collect any solution IDs used in boundaries/inner_boundaries into pqc_ids_
  std::set<int> all_pqc_ids(this->pqc_ids_.begin(), this->pqc_ids_.end());
  if (this->raw_boundaries_.size() > 0 && this->raw_boundaries_.hasAttribute("names")) {
    std::vector<std::string> side_names =
        Rcpp::as<std::vector<std::string>>(this->raw_boundaries_.names());
    for (const auto &side : side_names) {
      if (this->raw_boundaries_.containsElementNamed(side.c_str())) {
        Rcpp::List side_list = this->raw_boundaries_[side];
        if (side_list.containsElementNamed("sol_id")) {
          Rcpp::NumericVector sol_ids = side_list["sol_id"];
          for (int i = 0; i < sol_ids.size(); ++i) {
            all_pqc_ids.insert(static_cast<int>(sol_ids[i]));
          }
        }
      }
    }
  }
  if (this->raw_inner_boundaries_.size() > 0 &&
      this->raw_inner_boundaries_.containsElementNamed("sol_id")) {
    Rcpp::NumericVector inner_sols = this->raw_inner_boundaries_["sol_id"];
    for (int i = 0; i < inner_sols.size(); ++i) {
      all_pqc_ids.insert(static_cast<int>(inner_sols[i]));
    }
  }
  this->pqc_ids_.assign(all_pqc_ids.begin(), all_pqc_ids.end());

  DiffusionInitResult diff_res = DiffusionInitializer::initialize(
      setup[DIFFUSION_KEY], grid_res.pqc_mat, grid_res.transport_names,
      grid_res.n_cols, grid_res.n_rows, grid_res.dim, grid_res.s_x, grid_res.s_y,
      grid_res.constant_cells);
  this->pqc_mat_ = std::make_unique<PhreeqcMatrix>(std::move(grid_res.pqc_mat));
  this->diffusion_params_ = diff_res.params;
  this->boundaries_ = diff_res.boundaries_rcpp;
  this->inner_boundaries_ = diff_res.inner_boundaries_rcpp;
  this->alpha_x_ = diff_res.alpha_x_rcpp;
  this->alpha_y_ = diff_res.alpha_y_rcpp;

  // 3. Chemistry initialization
  ChemistryInitResult chem_res = ChemistryInitializer::initialize(
      setup[CHEMISTRY_KEY], grid_res.n_cols * grid_res.n_rows,
      grid_res.database, grid_res.pqc_script, grid_res.with_h0_o0,
      grid_res.with_redox, this->pqc_ids_);
  this->chemistry_params_ = chem_res.params;
  this->chem_hooks_ = chem_res.chem_hooks_rcpp;
  this->dht_species_ = chem_res.params.dht_species;
  this->interp_species_ = chem_res.params.interp_species;
  this->ai_surrogate_input_script_ = chem_res.params.ai_surrogate_input_script;
}

void InitialList::importList(const Rcpp::List &setup, bool minimal) {
  this->dim_ = Rcpp::as<std::uint8_t>(setup[static_cast<int>(ExportList::GRID_DIM)]);

  Rcpp::NumericVector grid_specs =
      setup[static_cast<int>(ExportList::GRID_SPECS)];
  this->n_rows_ = static_cast<std::uint32_t>(grid_specs[0]);
  this->n_cols_ = static_cast<std::uint32_t>(grid_specs[1]);

  Rcpp::NumericVector spatial =
      setup[static_cast<int>(ExportList::GRID_SPATIAL)];
  this->s_y_ = spatial[0];
  this->s_x_ = spatial[1];

  this->constant_cells_ = Rcpp::as<std::vector<std::uint32_t>>(
      setup[static_cast<int>(ExportList::GRID_CONSTANT)]);

  this->porosity_ = Rcpp::as<std::vector<double>>(
      setup[static_cast<int>(ExportList::GRID_POROSITY)]);

  if (!minimal) {
    this->initial_grid_ = Field(setup[static_cast<int>(ExportList::GRID_INITIAL)]);
  }

  this->transport_names_ = Rcpp::as<std::vector<std::string>>(
      setup[static_cast<int>(ExportList::DIFFU_TRANSPORT)]);

  if (!minimal) {
    this->boundaries_ =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_BOUNDARIES)]);
    this->inner_boundaries_ =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_INNER_BOUNDARIES)]);
    this->alpha_x_ =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_ALPHA_X)]);
    this->alpha_y_ =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_ALPHA_Y)]);

    this->diffusion_params_.dim = this->dim_;
    this->diffusion_params_.n_cols = this->n_cols_;
    this->diffusion_params_.n_rows = this->n_rows_;
    this->diffusion_params_.s_x = this->s_x_;
    this->diffusion_params_.s_y = this->s_y_;
    this->diffusion_params_.constant_cells = this->constant_cells_;
    this->diffusion_params_.transport_names = this->transport_names_;
    this->diffusion_params_.boundaries = DiffusionInitializer::boundaryMapFromRcpp(
        this->transport_names_, this->boundaries_, this->n_cols_, this->n_rows_);
    this->diffusion_params_.inner_boundaries =
        DiffusionInitializer::innerBoundaryMapFromRcpp(
            this->transport_names_, this->inner_boundaries_);
    this->diffusion_params_.alpha_x = Field(this->alpha_x_);
    this->diffusion_params_.alpha_y = Field(this->alpha_y_);
  }

  this->database_ =
      Rcpp::as<std::string>(setup[static_cast<int>(ExportList::CHEM_DATABASE)]);
  this->pqc_script_ = Rcpp::as<std::string>(
      setup[static_cast<int>(ExportList::CHEM_PQC_SCRIPT)]);
  this->with_h0_o0_ =
      Rcpp::as<bool>(setup[static_cast<int>(ExportList::CHEM_PQC_WITH_H0_O0)]);
  this->with_redox_ =
      Rcpp::as<bool>(setup[static_cast<int>(ExportList::CHEM_PQC_WITH_REDOX)]);
  this->field_header_ = Rcpp::as<std::vector<std::string>>(
      setup[static_cast<int>(ExportList::CHEM_FIELD_HEADER)]);
  this->pqc_ids_ = Rcpp::as<std::vector<int>>(
      setup[static_cast<int>(ExportList::CHEM_PQC_IDS)]);

  this->dht_species_ = NamedVector<std::uint32_t>(
      setup[static_cast<int>(ExportList::CHEM_DHT_SPECIES)]);

  this->interp_species_ = Rcpp::as<NamedVector<std::uint32_t>>(
      setup[static_cast<int>(ExportList::CHEM_INTERP_SPECIES)]);

  this->chem_hooks_ =
      Rcpp::as<Rcpp::List>(setup[static_cast<int>(ExportList::CHEM_HOOKS)]);

  this->ai_surrogate_input_script_ = Rcpp::as<std::string>(
      setup[static_cast<int>(ExportList::AI_SURROGATE_INPUT_SCRIPT)]);

  this->chemistry_params_.total_grid_cells = this->n_cols_ * this->n_rows_;
  this->chemistry_params_.database = this->database_;
  this->chemistry_params_.pqc_script = this->pqc_script_;
  this->chemistry_params_.with_h0_o0 = this->with_h0_o0_;
  this->chemistry_params_.with_redox = this->with_redox_;
  this->chemistry_params_.pqc_ids = this->pqc_ids_;
  this->chemistry_params_.dht_species = this->dht_species_;
  this->chemistry_params_.interp_species = this->interp_species_;
  this->chemistry_params_.ai_surrogate_input_script = this->ai_surrogate_input_script_;

  if (this->chem_hooks_.size() > 0) {
    if (this->chem_hooks_.containsElementNamed("dht_fill")) {
      this->chemistry_params_.hooks.dht_fill = this->chem_hooks_["dht_fill"];
    }
    if (this->chem_hooks_.containsElementNamed("dht_fuzz")) {
      this->chemistry_params_.hooks.dht_fuzz = this->chem_hooks_["dht_fuzz"];
    }
    if (this->chem_hooks_.containsElementNamed("interp_pre")) {
      this->chemistry_params_.hooks.interp_pre = this->chem_hooks_["interp_pre"];
    }
    if (this->chem_hooks_.containsElementNamed("interp_post")) {
      this->chemistry_params_.hooks.interp_post = this->chem_hooks_["interp_post"];
    }
  }
}

Rcpp::List InitialList::exportList() {
  Rcpp::List out(static_cast<int>(ExportList::ENUM_SIZE));

  out[static_cast<int>(ExportList::GRID_DIM)] = this->dim_;
  out[static_cast<int>(ExportList::GRID_SPECS)] =
      Rcpp::NumericVector::create(this->n_rows_, this->n_cols_);
  out[static_cast<int>(ExportList::GRID_SPATIAL)] =
      Rcpp::NumericVector::create(this->s_y_, this->s_x_);
  out[static_cast<int>(ExportList::GRID_CONSTANT)] =
      Rcpp::wrap(this->constant_cells_);
  out[static_cast<int>(ExportList::GRID_POROSITY)] = Rcpp::wrap(this->porosity_);
  out[static_cast<int>(ExportList::GRID_INITIAL)] = this->initial_grid_.asSEXP();

  out[static_cast<int>(ExportList::DIFFU_TRANSPORT)] =
      Rcpp::wrap(this->transport_names_);
  out[static_cast<int>(ExportList::DIFFU_BOUNDARIES)] = this->boundaries_;
  out[static_cast<int>(ExportList::DIFFU_INNER_BOUNDARIES)] =
      this->inner_boundaries_;
  out[static_cast<int>(ExportList::DIFFU_ALPHA_X)] = this->alpha_x_;
  out[static_cast<int>(ExportList::DIFFU_ALPHA_Y)] = this->alpha_y_;

  out[static_cast<int>(ExportList::CHEM_DATABASE)] = Rcpp::wrap(this->database_);
  out[static_cast<int>(ExportList::CHEM_PQC_SCRIPT)] =
      Rcpp::wrap(this->pqc_script_);
  out[static_cast<int>(ExportList::CHEM_PQC_WITH_H0_O0)] =
      Rcpp::wrap(this->with_h0_o0_);
  out[static_cast<int>(ExportList::CHEM_PQC_WITH_REDOX)] =
      Rcpp::wrap(this->with_redox_);
  out[static_cast<int>(ExportList::CHEM_FIELD_HEADER)] =
      Rcpp::wrap(this->field_header_);
  out[static_cast<int>(ExportList::CHEM_PQC_IDS)] = Rcpp::wrap(this->pqc_ids_);
  out[static_cast<int>(ExportList::CHEM_DHT_SPECIES)] = this->dht_species_;
  out[static_cast<int>(ExportList::CHEM_INTERP_SPECIES)] =
      Rcpp::wrap(this->interp_species_);
  out[static_cast<int>(ExportList::CHEM_HOOKS)] = this->chem_hooks_;
  out[static_cast<int>(ExportList::AI_SURROGATE_INPUT_SCRIPT)] =
      this->ai_surrogate_input_script_;

  return out;
}

void InitialList::exportHDF5(const std::string &filePath) {
  HighFive::File file(filePath, HighFive::File::Overwrite);

  // 1. /Grid
  auto gridGroup = file.createGroup("Grid");
  gridGroup.createDataSet("MemoryOrder", 1);
  gridGroup.createDataSet("Dimensionality", static_cast<int>(this->dim_));
  gridGroup.createDataSet("Cells", std::vector<uint32_t>{this->n_rows_, this->n_cols_});
  gridGroup.createDataSet("Size", std::vector<double>{this->s_y_, this->s_x_});
  gridGroup.createDataSet("ConstantCells", this->constant_cells_);
  gridGroup.createDataSet("Porosity/Length", static_cast<uint32_t>(this->porosity_.size()));
  gridGroup.createDataSet("Porosity/Data", this->porosity_);

  // 2. /PhreeqcMatrix
  if (this->pqc_mat_) {
    auto pqcGroup = file.createGroup("PhreeqcMatrix");
    auto exp = this->pqc_mat_->subset(this->pqc_ids_).get(PhreeqcMatrix::VectorExportType::ROW_MAJOR, false);
    pqcGroup.createDataSet("Names", exp.names);
    size_t n_rows_pqc = this->pqc_ids_.size();
    size_t n_cols_pqc = exp.names.size();
    std::vector<std::vector<double>> mat_data(n_rows_pqc, std::vector<double>(n_cols_pqc));
    for (size_t r = 0; r < n_rows_pqc; ++r) {
      for (size_t c = 0; c < n_cols_pqc; ++c) {
        mat_data[r][c] = exp.values[r * n_cols_pqc + c];
      }
    }
    pqcGroup.createDataSet("Data", mat_data);
  }

  // 3. /InitialConditions
  auto initGroup = file.createGroup("InitialConditions");
  initGroup.createDataSet("Names", this->initial_grid_.GetProps());
  initGroup.createDataSet("Data", this->initial_grid_.As2DVector());

  // 4. /Diffusion
  auto diffGroup = file.createGroup("Diffusion");
  diffGroup.createDataSet("Names", this->transport_names_);

  Field alpha_x_field(this->alpha_x_);
  Field alpha_y_field(this->alpha_y_);
  if (!alpha_x_field.GetProps().empty()) {
    diffGroup.createDataSet("Alpha/x", alpha_x_field[alpha_x_field.GetProps()[0]]);
  }
  if (!alpha_y_field.GetProps().empty()) {
    diffGroup.createDataSet("Alpha/y", alpha_y_field[alpha_y_field.GetProps()[0]]);
  }

  if (this->raw_boundaries_.size() > 0 && this->raw_boundaries_.hasAttribute("names")) {
    auto boundGroup = diffGroup.createGroup("Boundaries");
    std::vector<std::string> side_names = Rcpp::as<std::vector<std::string>>(this->raw_boundaries_.names());
    for (const auto &side : side_names) {
      if (this->raw_boundaries_.containsElementNamed(side.c_str())) {
        Rcpp::List side_list = this->raw_boundaries_[side];
        if (side_list.containsElementNamed("cell") &&
            side_list.containsElementNamed("sol_id")) {
          Rcpp::NumericVector cells = side_list["cell"];
          Rcpp::NumericVector sol_ids = side_list["sol_id"];
          size_t n_elem = cells.size();
          std::vector<std::vector<int>> mat(n_elem, std::vector<int>(3, 0));
          for (size_t i = 0; i < n_elem; ++i) {
            mat[i][0] = static_cast<int>(cells[i]) - 1;
            mat[i][1] = 0;
            mat[i][2] = static_cast<int>(sol_ids[i]);
          }
          boundGroup.createDataSet(side, mat);
        }
      }
    }
  }

  // 5. /Chemistry
  auto chemGroup = file.createGroup("Chemistry");
  chemGroup.createDataSet("Database", this->database_);
  chemGroup.createDataSet("Input", this->pqc_script_);
  chemGroup.createDataSet("PhreeqcIDs", this->pqc_ids_);
  chemGroup.createDataSet("Options/H0O0", this->with_h0_o0_);
  chemGroup.createDataSet("Options/WithRedox", this->with_redox_);
  if (!this->dht_species_.empty() && !this->dht_species_.getNames().empty()) {
    chemGroup.createDataSet("dht_species/Names", this->dht_species_.getNames());
    chemGroup.createDataSet("dht_species/Digits", this->dht_species_.getValues());
  }
  if (!this->interp_species_.empty() && !this->interp_species_.getNames().empty()) {
    chemGroup.createDataSet("pht_species/Names", this->interp_species_.getNames());
    chemGroup.createDataSet("pht_species/Digits", this->interp_species_.getValues());
  }

  // 6. /Simulation
  if (!this->hdf5_timesteps_.empty()) {
    auto simGroup = file.createGroup("Simulation");
    simGroup.createDataSet("Timesteps", this->hdf5_timesteps_);
  }
}

void InitialList::importHDF5(const std::string &path, bool minimal) {
  SimulationInitData data = HDF5Reader::readInitFile(path);
  this->dim_ = data.dim;
  this->n_rows_ = data.n_rows;
  this->n_cols_ = data.n_cols;
  this->s_x_ = data.s_x;
  this->s_y_ = data.s_y;
  this->constant_cells_ = data.constant_cells;
  this->porosity_ = data.porosity;
  this->initial_grid_ = std::move(data.initial_grid);
  this->diffusion_params_ = std::move(data.diffusion_init);
  this->chemistry_params_ = std::move(data.chemistry_init);
  this->hdf5_timesteps_ = std::move(data.timesteps);
  this->transport_names_ = this->diffusion_params_.transport_names;
}

} // namespace poet
