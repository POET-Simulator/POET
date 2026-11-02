#include "ChemistryInitializer.hpp"

#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace poet {

ChemistryInitResult ChemistryInitializer::initialize(
    const Rcpp::List &chem_input,
    std::uint32_t total_cells,
    const std::string &database,
    const std::string &pqc_script,
    bool with_h0_o0,
    bool with_redox,
    const std::vector<int> &pqc_ids) {
  ChemistryInitResult res;

  res.params.total_grid_cells = total_cells;
  res.params.database = database;
  res.params.pqc_script = pqc_script;
  res.params.with_h0_o0 = with_h0_o0;
  res.params.with_redox = with_redox;
  res.params.pqc_ids = pqc_ids;

  if (chem_input.containsElementNamed("dht_species")) {
    res.params.dht_species = Rcpp::as<NamedVector<std::uint32_t>>(chem_input["dht_species"]);
  }

  if (chem_input.containsElementNamed("pht_species")) {
    res.params.interp_species = Rcpp::as<NamedVector<std::uint32_t>>(chem_input["pht_species"]);
  }

  static const std::set<std::string> valid_hook_names{
      "dht_fill", "dht_fuzz", "interp_pre", "interp_post"};

  if (chem_input.containsElementNamed("hooks")) {
    res.chem_hooks_rcpp = Rcpp::List(chem_input["hooks"]);
    std::vector<std::string> hook_names = res.chem_hooks_rcpp.names();

    for (const auto &name : hook_names) {
      if (valid_hook_names.find(name) == valid_hook_names.end()) {
        Rcpp::Rcerr << "ChemistryInitializer: Unknown chemistry hook: " << name << std::endl;
      }
    }

    if (res.chem_hooks_rcpp.containsElementNamed("dht_fill")) {
      res.params.hooks.dht_fill = res.chem_hooks_rcpp["dht_fill"];
    }
    if (res.chem_hooks_rcpp.containsElementNamed("dht_fuzz")) {
      res.params.hooks.dht_fuzz = res.chem_hooks_rcpp["dht_fuzz"];
    }
    if (res.chem_hooks_rcpp.containsElementNamed("interp_pre")) {
      res.params.hooks.interp_pre = res.chem_hooks_rcpp["interp_pre"];
    }
    if (res.chem_hooks_rcpp.containsElementNamed("interp_post")) {
      res.params.hooks.interp_post = res.chem_hooks_rcpp["interp_post"];
    }
  }

  if (chem_input.containsElementNamed("ai_surrogate_input_script")) {
    std::string script_path_str = chem_input["ai_surrogate_input_script"];
    std::error_code ec;
    std::filesystem::path script_path = std::filesystem::canonical(script_path_str, ec);

    if (ec || !std::filesystem::exists(script_path)) {
      throw std::runtime_error(
          "ChemistryInitializer: AI surrogate input script was not found at: " + script_path_str);
    }

    std::ifstream file(script_path);
    if (!file.is_open()) {
      throw std::runtime_error(
          "ChemistryInitializer: Failed to open AI surrogate input script: " + script_path.string());
    }

    std::stringstream buffer;
    buffer << file.rdbuf();
    std::string fileContent = buffer.str();

    std::string base_path = script_path.parent_path().string() + "/";
    fileContent += "\nai_surrogate_base_path <- \"" + base_path + "\"\n";

    res.params.ai_surrogate_input_script = std::move(fileContent);
  }

  return res;
}

} // namespace poet

