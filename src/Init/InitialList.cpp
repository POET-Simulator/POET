#include "InitialList.hpp"
#include "DataStructures/NamedVector.hpp"
#include "PhreeqcMatrix.hpp"
#include <Rcpp/internal/wrap.h>
#include <Rcpp/iostream/Rstreambuf.h>
#include <Rcpp/proxy/ProtectedProxy.h>
#include <Rcpp/vector/instantiation.h>
#include <cstdint>
#include <string>
#include <vector>

namespace poet {
void InitialList::initializeFromList(const Rcpp::List &setup) {
  PhreeqcMatrix phreeqc = prepareGrid(setup[grid_key]);
  initDiffusion(setup[diffusion_key], phreeqc);
  initChemistry(setup[chemistry_key]);
}

void InitialList::importList(const Rcpp::List &setup, bool minimal) {
  this->dim = Rcpp::as<uint8_t>(setup[static_cast<int>(ExportList::GRID_DIM)]);

  Rcpp::NumericVector grid_specs =
      setup[static_cast<int>(ExportList::GRID_SPECS)];
  this->n_rows = static_cast<std::uint32_t>(grid_specs[0]);
  this->n_cols = static_cast<std::uint32_t>(grid_specs[1]);

  Rcpp::NumericVector spatial =
      setup[static_cast<int>(ExportList::GRID_SPATIAL)];
  this->s_y = spatial[0];
  this->s_x = spatial[1];

  this->constant_cells = Rcpp::as<std::vector<uint32_t>>(
      setup[static_cast<int>(ExportList::GRID_CONSTANT)]);

  this->porosity = Rcpp::as<std::vector<double>>(
      setup[static_cast<int>(ExportList::GRID_POROSITY)]);

  if (!minimal) {
    this->initial_grid =
        Rcpp::List(setup[static_cast<int>(ExportList::GRID_INITIAL)]);
  }

  this->transport_names = Rcpp::as<std::vector<std::string>>(
      setup[static_cast<int>(ExportList::DIFFU_TRANSPORT)]);
  if (!minimal) {
    this->boundaries =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_BOUNDARIES)]);
    this->inner_boundaries =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_INNER_BOUNDARIES)]);
    this->alpha_x =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_ALPHA_X)]);
    this->alpha_y =
        Rcpp::List(setup[static_cast<int>(ExportList::DIFFU_ALPHA_Y)]);
  }
  this->database =
      Rcpp::as<std::string>(setup[static_cast<int>(ExportList::CHEM_DATABASE)]);
  this->pqc_script = Rcpp::as<std::string>(
      setup[static_cast<int>(ExportList::CHEM_PQC_SCRIPT)]);
  this->with_h0_o0 =
      Rcpp::as<bool>(setup[static_cast<int>(ExportList::CHEM_PQC_WITH_H0_O0)]);
  this->with_redox =
      Rcpp::as<bool>(setup[static_cast<int>(ExportList::CHEM_PQC_WITH_REDOX)]);
  this->field_header = Rcpp::as<std::vector<std::string>>(
      setup[static_cast<int>(ExportList::CHEM_FIELD_HEADER)]);
  this->pqc_ids = Rcpp::as<std::vector<int>>(
      setup[static_cast<int>(ExportList::CHEM_PQC_IDS)]);
  //   this->pqc_solutions = Rcpp::as<std::vector<std::string>>(
  //       setup[static_cast<int>(ExportList::CHEM_PQC_SOLUTIONS)]);
  //   this->pqc_solution_primaries = Rcpp::as<std::vector<std::string>>(
  //       setup[static_cast<int>(ExportList::CHEM_PQC_SOLUTION_PRIMARY)]);
  //   this->pqc_exchanger =
  //       Rcpp::List(setup[static_cast<int>(ExportList::CHEM_PQC_EXCHANGER)]);
  //   this->pqc_kinetics =
  //       Rcpp::List(setup[static_cast<int>(ExportList::CHEM_PQC_KINETICS)]);
  //   this->pqc_equilibrium =
  //       Rcpp::List(setup[static_cast<int>(ExportList::CHEM_PQC_EQUILIBRIUM)]);
  //   this->pqc_surface_comps =
  //       Rcpp::List(setup[static_cast<int>(ExportList::CHEM_PQC_SURFACE_COMPS)]);
  //   this->pqc_surface_charges =
  //       Rcpp::List(setup[static_cast<int>(ExportList::CHEM_PQC_SURFACE_CHARGES)]);

  this->dht_species = NamedVector<uint32_t>(
      setup[static_cast<int>(ExportList::CHEM_DHT_SPECIES)]);

  this->interp_species = Rcpp::as<NamedVector<uint32_t>>(
      setup[static_cast<int>(ExportList::CHEM_INTERP_SPECIES)]);

  this->chem_hooks =
      Rcpp::as<Rcpp::List>(setup[static_cast<int>(ExportList::CHEM_HOOKS)]);

  this->ai_surrogate_input_script = Rcpp::as<std::string>(
      setup[static_cast<int>(ExportList::AI_SURROGATE_INPUT_SCRIPT)]);

  // missing in init files written before this option existed
  if (setup.size() > static_cast<int>(ExportList::CHEM_SURROGATE_EXCLUDE_IDS)) {
    this->surrogate_exclude_ids = Rcpp::as<std::vector<int>>(
        setup[static_cast<int>(ExportList::CHEM_SURROGATE_EXCLUDE_IDS)]);
  }

  // missing in init files written before this option existed: pH and pe
  if (setup.size() >
      static_cast<int>(ExportList::CHEM_PQC_OPTIONAL_ESSENTIALS)) {
    this->optional_essentials = static_cast<OptionalEssentials>(Rcpp::as<int>(
        setup[static_cast<int>(ExportList::CHEM_PQC_OPTIONAL_ESSENTIALS)]));
  }
}

Rcpp::List InitialList::exportList() {
  Rcpp::NumericVector grid_specs(2);
  grid_specs[0] = this->n_rows;
  grid_specs[1] = this->n_cols;
  grid_specs.names() = Rcpp::CharacterVector::create("n_rows", "n_cols");

  Rcpp::NumericVector grid_spatial(2);
  grid_spatial[0] = this->s_y;
  grid_spatial[1] = this->s_x;
  grid_spatial.names() = Rcpp::CharacterVector::create("s_y", "s_x");

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("grid_dim")                  = this->dim,
    Rcpp::Named("grid_specs")                = grid_specs,
    Rcpp::Named("grid_spatial")              = grid_spatial,
    Rcpp::Named("grid_constant")             = Rcpp::wrap(this->constant_cells),
    Rcpp::Named("grid_porosity")             = Rcpp::wrap(this->porosity),
    Rcpp::Named("grid_initial")              = this->initial_grid,
    Rcpp::Named("diffu_transport")           = Rcpp::wrap(this->transport_names),
    Rcpp::Named("diffu_boundaries")          = this->boundaries,
    Rcpp::Named("diffu_inner_boundaries")    = this->inner_boundaries,
    Rcpp::Named("diffu_alpha_x")             = this->alpha_x,
    Rcpp::Named("diffu_alpha_y")             = this->alpha_y,
    Rcpp::Named("chem_database")             = Rcpp::wrap(this->database),
    Rcpp::Named("chem_pqc_script")           = Rcpp::wrap(this->pqc_script),
    Rcpp::Named("chem_with_h0_o0")           = Rcpp::wrap(this->with_h0_o0),
    Rcpp::Named("chem_with_redox")           = Rcpp::wrap(this->with_redox),
    Rcpp::Named("chem_pqc_ids")              = Rcpp::wrap(this->pqc_ids),
    Rcpp::Named("chem_field_header")         = Rcpp::wrap(this->field_header),
    Rcpp::Named("chem_dht_species")          = this->dht_species,
    Rcpp::Named("chem_interp_species")       = Rcpp::wrap(this->interp_species),
    Rcpp::Named("chem_hooks")                = this->chem_hooks,
    Rcpp::Named("ai_surrogate_input_script") = Rcpp::wrap(this->ai_surrogate_input_script),
    Rcpp::Named("chem_surrogate_exclude_ids") = Rcpp::wrap(this->surrogate_exclude_ids),
    Rcpp::Named("chem_pqc_optional_essentials") = static_cast<int>(this->optional_essentials)
  );

  return out;
}
} // namespace poet