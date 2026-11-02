#include "Init/InitialList.hpp"
#include "poet.hpp"

#include <CLI/CLI.hpp>
#include <RInside.h>
#include <Rcpp.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
  // 1. Parse command line arguments before initializing R
  CLI::App app{"POET Initializer - POET R script to POET qs/rds converter"};

  std::string input_script;
  app.add_option("PoetScript.R", input_script, "POET R script to convert")
      ->required()
      ->check(CLI::ExistingFile);

  std::string output_file;
  app.add_option("-n,--name,-o,--output", output_file,
                 "Name of the output file without file extension");

  bool setwd{false};
  app.add_flag("-s,--setwd", setwd,
               "Set working directory to the directory of the input script")
      ->default_val(false);

  bool asRDS{false};
  auto *rds_flag = app.add_flag("-r,--rds", asRDS, "Save output as .rds")
                       ->default_val(false);

  bool asQS{false};
  auto *qs_flag = app.add_flag("-q,--qs", asQS, "Save output as .qs")
                      ->default_val(false);

  rds_flag->excludes(qs_flag);

  CLI11_PARSE(app, argc, argv);

  try {
    std::filesystem::path script_path = std::filesystem::canonical(input_script);

    // If output file is not specified, default to input file stem in current directory
    if (output_file.empty()) {
      std::filesystem::path default_out = std::filesystem::current_path() / script_path.stem();
      output_file = default_out.string();
    }

    bool asHDF5 = !asRDS && !asQS;

    // Append appropriate file extension
    if (asRDS) {
      if (output_file.rfind(".rds") == std::string::npos) {
        output_file += ".rds";
      }
    } else if (asQS) {
      if (output_file.rfind(".qs") == std::string::npos) {
        output_file += ".qs";
      }
    } else {
      if (output_file.rfind(".h5") == std::string::npos &&
          output_file.rfind(".hdf5") == std::string::npos) {
        output_file += ".h5";
      }
    }

    // Set working directory to the directory of the input script if requested
    if (setwd) {
      std::filesystem::current_path(script_path.parent_path());
    }

    // 2. Initialize RInside runtime
    RInside R;

    R.parseEvalQ("suppressPackageStartupMessages(library(Rcpp))");
    R.parseEvalQ(init_r_library);
    R.parseEvalQ(kin_r_library);

    // Sync R working directory with current working directory
    if (setwd) {
      Rcpp::Function("setwd")(Rcpp::wrap(std::filesystem::current_path().string()));
    }

    std::cout << "Using script " << script_path.string() << std::endl;
    Rcpp::Function("source")(script_path.string());

    // 3. Validate existence of setup list
    Rcpp::Environment global_env = Rcpp::Environment::global_env();
    if (!global_env.exists("setup")) {
      std::cerr << "Error: Sourced script '" << script_path.string()
                << "' does not define a 'setup' variable." << std::endl;
      return EXIT_FAILURE;
    }

    SEXP setup_sexp = global_env["setup"];
    if (!Rf_isVectorList(setup_sexp)) {
      std::cerr << "Error: Variable 'setup' in script '" << script_path.string()
                << "' is not an R list." << std::endl;
      return EXIT_FAILURE;
    }

    Rcpp::List setup(setup_sexp);

    // 4. Run initialization pipeline
    poet::InitialList init(R);
    init.initializeFromList(setup);

    // 5. Save serialized configuration
    if (asHDF5) {
      init.exportHDF5(output_file);
      std::cout << "Saved HDF5 result to " << output_file << std::endl;
    } else {
      Rcpp::List exported = init.exportList();
      Rcpp::Function SaveRObj_R("SaveRObj");
      SaveRObj_R(exported, output_file);
      std::cout << "Saved result to " << output_file << std::endl;
    }
    return EXIT_SUCCESS;

  } catch (const Rcpp::exception &e) {
    std::cerr << "R error: " << e.what() << std::endl;
    return EXIT_FAILURE;
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
