#include "CommandLineParser.hpp"

#include "Base/Macros.hpp"
#include "Base/RInsidePOET.hpp"

#include <CLI/CLI.hpp>
#include <RInside.h>
#include <Rcpp.h>
#include <iostream>

namespace poet {

CommandLineParser::ParseResult
CommandLineParser::parse(int argc, char **argv, RuntimeParameters &params,
                         int rank) {
  CLI::App app{"POET - Potsdam rEactive Transport simulator"};

  app.add_flag("-P,--progress", params.print_progress,
               "Print progress bar during chemical simulation");

  app.add_option(
         "-w,--work-package-size", params.work_package_size,
         "Work package size to distribute to each worker for chemistry module")
      ->check(CLI::PositiveNumber)
      ->default_val(RuntimeParameters::WORK_PACKAGE_SIZE_DEFAULT);

  // DHT options
  auto *dht_group = app.add_option_group("DHT", "DHT related options");
  dht_group->add_flag("--dht", params.use_dht, "Enable DHT");
  dht_group
      ->add_option("--dht-size", params.dht_size,
                   "DHT size per process in Megabyte")
      ->check(CLI::PositiveNumber)
      ->default_val(RuntimeParameters::DHT_SIZE_DEFAULT);
  dht_group->add_option(
      "--dht-snaps", params.dht_snaps,
      "Save snapshots of DHT to disk: \n0 = disabled (default)\n1 = After "
      "simulation\n2 = After each iteration");

  // Interpolation options
  auto *interp_group =
      app.add_option_group("Interpolation", "Interpolation related options");
  interp_group->add_flag("--interp", params.use_interp, "Enable interpolation");
  interp_group
      ->add_option("--interp-size", params.interp_size,
                   "Size of the interpolation table in Megabyte")
      ->check(CLI::PositiveNumber)
      ->default_val(RuntimeParameters::INTERP_SIZE_DEFAULT);
  interp_group
      ->add_option("--interp-min", params.interp_min_entries,
                   "Minimum number of entries in the interpolation table")
      ->check(CLI::PositiveNumber)
      ->default_val(RuntimeParameters::INTERP_MIN_ENTRIES_DEFAULT);
  interp_group
      ->add_option(
          "--interp-bucket-entries", params.interp_bucket_entries,
          "Maximum number of entries in each bucket of the interpolation table")
      ->check(CLI::PositiveNumber)
      ->default_val(RuntimeParameters::INTERP_BUCKET_ENTRIES_DEFAULT);

  app.add_flag("--ai-surrogate", params.use_ai_surrogate,
               "Enable AI surrogate for chemistry module");

  app.add_flag("--rds", params.as_rds,
               "Save output as .rds file instead of default HDF5");
  app.add_flag("--qs", params.as_qs,
               "Save output as .qs file instead of default HDF5");

  app.add_option("--checkpoint-interval", params.checkpoint_interval,
                 "Save checkpoint every N iterations (0 = disabled)")
      ->default_val(0);

  app.add_option("--resume", params.resume_file,
                 "Resume simulation from checkpoint HDF5 file");

  app.add_option("--snapshot-interval", params.snapshot_interval,
                 "Save output snapshot every N iterations (0 = only final)")
      ->default_val(0);

  std::string comp_str = "deflate";
  std::vector<std::string> valid_compressions = {"deflate", "none"};
#ifdef POET_HAVE_ZSTD
  valid_compressions.push_back("zstd");
#endif
#ifdef POET_HAVE_BLOSC
  valid_compressions.push_back("blosc");
#endif

  std::string comp_help = "HDF5 compression algorithm. Available: [deflate, none";
#ifdef POET_HAVE_ZSTD
  comp_help += ", zstd";
#endif
#ifdef POET_HAVE_BLOSC
  comp_help += ", blosc";
#endif
  comp_help += "] (default: deflate)";

  app.add_option("--compression", comp_str, comp_help)
      ->check(CLI::IsMember(valid_compressions, CLI::ignore_case))
      ->default_val("deflate");

  app.add_option("--compression-level", params.compression_level,
                 "Compression level (deflate/blosc: 1-9, zstd: 1-19, default: 3)")
      ->check(CLI::Range(1, 19))
      ->default_val(3);

  app.add_option("runtime_file", params.runtime_file,
                 "Runtime R script defining the simulation")
      ->required()
      ->check(CLI::ExistingFile);

  app.add_option(
         "init_file", params.init_file,
         "Initial simulation file (.h5, .qs2, .rds) produced by poet_init")
      ->required()
      ->check(CLI::ExistingFile);

  app.add_option("out_dir", params.out_dir,
                 "Output directory of the simulation")
      ->required();

  try {
    app.parse(argc, argv);
  } catch (const CLI::CallForHelp &e) {
    if (rank == 0) {
      std::cout << app.help() << std::endl;
    }
    return ParseResult::HELP;
  } catch (const CLI::ParseError &e) {
    if (rank == 0) {
      std::cerr << e.what() << std::endl;
    }
    return ParseResult::ERROR;
  }

  // Set output extension
  bool is_hdf5_init = (params.init_file.rfind(".h5") != std::string::npos ||
                       params.init_file.rfind(".hdf5") != std::string::npos);

  params.out_ext = "h5";
  if (params.as_rds) {
    params.out_ext = "rds";
  } else if (params.as_qs) {
    params.out_ext = "qs";
  }

  std::string comp_lower = comp_str;
  std::transform(comp_lower.begin(), comp_lower.end(), comp_lower.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  if (comp_lower == "none") {
    params.compression_type = CompressionType::NONE;
  } else if (comp_lower == "deflate") {
    params.compression_type = CompressionType::DEFLATE;
  } else if (comp_lower == "zstd") {
    params.compression_type = CompressionType::ZSTD;
  } else if (comp_lower == "blosc") {
    params.compression_type = CompressionType::BLOSC;
  }

  if (rank == 0) {
    MSG("Output format/extension is " + params.out_ext);
    if (params.out_ext == "h5") {
      MSG("HDF5 compression is " + comp_lower +
          " (level " + std::to_string(params.compression_level) + ")");
    }
    MSG("Work Package Size: " + std::to_string(params.work_package_size));
    MSG("DHT is " + BOOL_PRINT(params.use_dht));
    MSG("AI Surrogate is " + BOOL_PRINT(params.use_ai_surrogate));

    if (params.use_dht) {
      MSG("DHT size per process (Megabyte) = " +
          std::to_string(params.dht_size));
      MSG("DHT save snapshots is " + BOOL_PRINT(params.dht_snaps));
    }

    if (params.use_interp) {
      MSG("PHT interpolation enabled: " + BOOL_PRINT(params.use_interp));
      MSG("PHT interp-size = " + std::to_string(params.interp_size));
      MSG("PHT interp-min  = " + std::to_string(params.interp_min_entries));
      MSG("PHT interp-bucket-entries = " +
          std::to_string(params.interp_bucket_entries));
    }
  }

  // Parse R input files
  try {
    poet::RInsidePOET &R = poet::RInsidePOET::getInstance();
    R.parseEval(kin_r_library);

    poet::DEFunc source_R("source");

    if (!is_hdf5_init) {
      poet::DEFunc ReadRObj_R("ReadRObj");
      params.init_params = ReadRObj_R(params.init_file);
    }

    Rcpp::List rt_setup = source_R(params.runtime_file, Rcpp::Named("local", true));
    rt_setup = rt_setup["value"];
    rt_setup["out_ext"] = params.out_ext;

    if (rt_setup.containsElementNamed("timesteps")) {
      params.timesteps = Rcpp::as<std::vector<double>>(rt_setup["timesteps"]);
    }

    if (rt_setup.containsElementNamed("store_result")) {
      SEXP sr = rt_setup["store_result"];
      if (Rf_isLogical(sr)) {
        Rcpp::LogicalVector lv(sr);
        if (lv.size() > 0 && lv[0] == TRUE) {
          params.store_result_mode = StoreResultMode::ALL_ITERATIONS;
          if (rt_setup.containsElementNamed("out_save")) {
            SEXP os = rt_setup["out_save"];
            if (Rf_isInteger(os) || Rf_isReal(os)) {
              params.store_result_mode = StoreResultMode::SELECTED_ITERATIONS;
              params.store_result_iterations = Rcpp::as<std::vector<uint32_t>>(os);
            }
          }
        } else {
          params.store_result_mode = StoreResultMode::LAST_ITERATION;
        }
      } else if (Rf_isInteger(sr) || Rf_isReal(sr)) {
        params.store_result_mode = StoreResultMode::SELECTED_ITERATIONS;
        params.store_result_iterations = Rcpp::as<std::vector<uint32_t>>(sr);
      }
    } else if (rt_setup.containsElementNamed("out_save")) {
      SEXP os = rt_setup["out_save"];
      if (Rf_isInteger(os) || Rf_isReal(os)) {
        params.store_result_mode = StoreResultMode::SELECTED_ITERATIONS;
        params.store_result_iterations = Rcpp::as<std::vector<uint32_t>>(os);
      }
    }
  } catch (const std::exception &e) {
    if (rank == 0) {
      ERRMSG("Error while parsing R scripts: " + std::string(e.what()));
    }
    return ParseResult::ERROR;
  }

  return ParseResult::OK;
}

} // namespace poet
