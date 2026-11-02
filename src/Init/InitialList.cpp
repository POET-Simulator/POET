#include "InitialList.hpp"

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
  DiffusionInitResult diff_res = DiffusionInitializer::initialize(
      setup[DIFFUSION_KEY], grid_res.pqc_mat, grid_res.transport_names,
      grid_res.n_cols, grid_res.n_rows, grid_res.dim, grid_res.s_x, grid_res.s_y,
      grid_res.constant_cells);
  this->diffusion_params_ = diff_res.params;
  this->boundaries_ = diff_res.boundaries_rcpp;
  this->inner_boundaries_ = diff_res.inner_boundaries_rcpp;
  this->alpha_x_ = diff_res.alpha_x_rcpp;
  this->alpha_y_ = diff_res.alpha_y_rcpp;

  // 3. Chemistry initialization
  ChemistryInitResult chem_res = ChemistryInitializer::initialize(
      setup[CHEMISTRY_KEY], grid_res.n_cols * grid_res.n_rows,
      grid_res.database, grid_res.pqc_script, grid_res.with_h0_o0,
      grid_res.with_redox, grid_res.pqc_ids);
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

} // namespace poet
