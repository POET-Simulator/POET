#include "SimulationMaster.hpp"

#include "Base/Macros.hpp"
#include "Base/RInsidePOET.hpp"
#include "Chemistry/ChemistryMaster.hpp"
#include "Chemistry/Surrogates/AiSurrogateHook.hpp"
#include "Core/ISimulationHook.hpp"
#include "Core/SimulationLoop.hpp"
#include "Core/SimulationState.hpp"
#include "Core/SurrogateSetupHelper.hpp"
#include "IO/Datatypes.hpp"
#include "IO/HDF5Functions.hpp"
#include "IO/HDF5Writer.hpp"
#include "IO/XDMFWriter.hpp"
#include "Init/InitialList.hpp"
#include "Transport/DiffusionModule.hpp"

#include <RInside.h>
#include <Rcpp.h>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <memory>

namespace poet {

struct SimulationMaster::Impl {
  std::unique_ptr<InitialList> init_list;
  std::unique_ptr<ChemistryMaster> chemistry;
  std::unique_ptr<DiffusionModule> diffusion;
  std::unique_ptr<SimulationState> state;
  std::unique_ptr<SimulationLoop> loop;
  std::unique_ptr<HDF5Writer> h5_writer;
  std::unique_ptr<XDMFWriter> xdmf_writer;
  std::unique_ptr<Rcpp::List> rt_setup;
  poet::DEFunc master_init_R;
  poet::DEFunc master_iteration_end_R;
  poet::DEFunc SaveRObj_R;
  double sim_start_t{0.0};
  double total_sim_time{0.0};
  uint32_t start_iter{1};
  double initial_sim_time{0.0};
  uint32_t n_rows{0};
  uint32_t n_cols{0};
};

SimulationMaster::SimulationMaster(MPI_Comm comm)
    : comm_(comm), impl_(std::make_unique<Impl>()) {}

SimulationMaster::~SimulationMaster() = default;

void SimulationMaster::initialize(const RuntimeParameters &params) {
  params_ = params;
  RInsidePOET &R = RInsidePOET::getInstance();

  R.parseEval(kin_r_library);
  impl_->master_init_R = DEFunc("master_init");
  impl_->master_iteration_end_R = DEFunc("master_iteration_end");
  impl_->SaveRObj_R = DEFunc("SaveRObj");

  bool is_hdf5_init = (params.init_file.rfind(".h5") != std::string::npos ||
                       params.init_file.rfind(".hdf5") != std::string::npos);

  impl_->init_list = std::make_unique<InitialList>(R);
  if (is_hdf5_init) {
    impl_->init_list->importHDF5(params.init_file, false /* is_worker = false */);
    if (params_.timesteps.empty() && impl_->init_list->hasTimestepsFromHDF5()) {
      params_.timesteps = impl_->init_list->getTimestepsFromHDF5();
    }
  } else {
    impl_->init_list->importList(params.init_params,
                                 false /* is_worker = false */);
  }

  MSG("RInside initialized on master process");

  Field grid = impl_->init_list->getInitialGrid();
  auto diff_init = impl_->init_list->getDiffusionInit();
  impl_->n_rows = diff_init.n_rows;
  impl_->n_cols = diff_init.n_cols;
  uint32_t total_cells = grid.GetRequestedVecSize();
  if (impl_->n_rows == 0 && impl_->n_cols == 0) {
    impl_->n_rows = 1;
    impl_->n_cols = total_cells;
  } else if (impl_->n_rows == 0) {
    impl_->n_rows = total_cells / impl_->n_cols;
  } else if (impl_->n_cols == 0) {
    impl_->n_cols = total_cells / impl_->n_rows;
  }
  double dx = (diff_init.s_x <= 0.0) ? 1.0 : diff_init.s_x;
  double dy = (diff_init.s_y <= 0.0) ? 1.0 : diff_init.s_y;

  std::filesystem::create_directories(params.out_dir);

  try {
    impl_->h5_writer = std::make_unique<HDF5Writer>(
        params.out_dir + "/output.h5", impl_->n_rows, impl_->n_cols,
        params.compression_type, params.compression_level);
    impl_->xdmf_writer = std::make_unique<XDMFWriter>(
        params.out_dir + "/output.xdmf", "output.h5", 0.0, 0.0, dy, dx);
  } catch (const std::exception &e) {
    ERRMSG("Failed to initialize HDF5/XDMF writers: " + std::string(e.what()));
  }

  if (!params.resume_file.empty()) {
    Checkpoint_s chk{.chemField = grid, .transField = grid};
    if (read_checkpoint(params.resume_file, chk) == 0) {
      impl_->start_iter = chk.iteration + 1;
      impl_->initial_sim_time = chk.simTime;
      MSG("Resuming simulation from iteration " +
          std::to_string(impl_->start_iter) + " with simTime " +
          std::to_string(impl_->initial_sim_time));
    } else {
      ERRMSG("Failed to read checkpoint: " + params.resume_file);
    }
  }

  if (impl_->start_iter == 1 &&
      params.shouldStoreIteration(0, params_.timesteps.size()) &&
      impl_->h5_writer && impl_->xdmf_writer) {
    impl_->h5_writer->addIteration(0, impl_->initial_sim_time, grid);
    std::vector<std::string> all_species = grid.GetProps();
    impl_->xdmf_writer->addIteration(0, impl_->initial_sim_time, all_species,
                                    impl_->n_rows, impl_->n_cols);
  }

  MPI_Barrier(comm_);

  impl_->chemistry = std::make_unique<ChemistryMaster>(
      params.work_package_size, impl_->init_list->getChemistryInit(), comm_);
  const SurrogateSetup surr_setup = {
      detail::bcastSpeciesNames(grid, 0, comm_),
      detail::bcastBaseTotals(grid, 0, comm_),
      detail::bcastHasID(grid, 0, comm_),
      params.use_dht,
      params.dht_size,
      params.dht_snaps,
      params.out_dir,
      params.use_interp,
      params.interp_bucket_entries,
      params.interp_size,
      params.interp_min_entries,
      params.use_ai_surrogate};

  impl_->chemistry->masterEnableSurrogates(surr_setup);

  // Initialize R runtime setup
  poet::DEFunc source_R("source");
  impl_->rt_setup = std::make_unique<Rcpp::List>();
  *impl_->rt_setup = source_R(params.runtime_file, Rcpp::Named("local", true));
  *impl_->rt_setup = (*impl_->rt_setup)["value"];
  (*impl_->rt_setup)["out_ext"] = params.out_ext;
  (*impl_->rt_setup)["export_r_objects"] = (params.as_rds || params.as_qs);
  (*impl_->rt_setup)["timesteps"] = Rcpp::wrap(params_.timesteps);

  *impl_->rt_setup =
      impl_->master_init_R(*impl_->rt_setup, params.out_dir, grid.asSEXP());

  R["out_ext"] = params.out_ext;
  R["out_dir"] = params.out_dir;

  if (params.use_ai_surrogate) {
    R.parseEvalQ(ai_surrogate_r_library);
    R["ai_surrogate_species"] =
        impl_->init_list->getChemistryInit().dht_species.getNames();
    const std::string ai_surrogate_input_script =
        impl_->init_list->getChemistryInit().ai_surrogate_input_script;
    MSG("AI: sourcing user-provided script");
    R.parseEvalQ(ai_surrogate_input_script);
    MSG("AI: initialize AI model");
    R.parseEval("model <- initiate_model()");
    R.parseEval("gpu_info()");
  }

  impl_->diffusion = std::make_unique<DiffusionModule>(
      impl_->init_list->getDiffusionInit(), grid);

  impl_->chemistry->masterSetField(grid);

  // Initialize SimulationState
  impl_->state = std::make_unique<SimulationState>(grid, grid);

  // Initialize SimulationLoop
  impl_->loop = std::make_unique<SimulationLoop>();

  // Transport step
  impl_->loop->setTransportStep([this](double dt, SimulationState &st) {
    impl_->diffusion->simulate(dt);
    st.getTransportField().update(impl_->diffusion->getField());
  });

  // Chemistry step
  impl_->loop->setChemistryStep([this](double dt, SimulationState &st) {
    // 1. Sync transport to chemistry
    st.syncTransportToChemistry();
    impl_->chemistry->getField().update(st.getChemistryField());

    // 2. Simulate chemistry
    impl_->chemistry->simulate(dt);

    // 3. Sync chemistry back to state
    st.getChemistryField().update(impl_->chemistry->getField());
  });

  // AI Surrogate hook
  if (params.use_ai_surrogate) {
    auto ai_hook = std::make_shared<AiSurrogateHook>(true);
    ai_hook->setPredictFunction([this](SimulationState &st,
                                       const std::vector<std::string> &) {
      RInsidePOET &R = RInsidePOET::getInstance();
      R["TMP"] = Rcpp::wrap(impl_->chemistry->getField().AsVector());
      R["TMP_PROPS"] = Rcpp::wrap(impl_->chemistry->getField().GetProps());
      R.parseEval(std::string(
          "predictors <- setNames(data.frame(matrix(TMP, nrow=" +
          std::to_string(impl_->chemistry->getField().GetRequestedVecSize()) +
          ")), TMP_PROPS)"));
      R.parseEval("predictors <- predictors[ai_surrogate_species]");
      R.parseEval("predictors_scaled <- preprocess(predictors)");
      R.parseEval(
          "aipreds_scaled <- prediction_step(model, predictors_scaled)");
      R.parseEval("aipreds <- postprocess(aipreds_scaled)");
      R.parseEval(
          "validity_vector <- validate_predictions(predictors, aipreds)");

      impl_->chemistry->set_ai_surrogate_validity_vector(
          R.parseEval("validity_vector"));

      std::vector<std::vector<double>> RTempField = R.parseEval(
          "set_valid_predictions(predictors, aipreds, validity_vector)");

      Field predictions_field =
          Field(R.parseEval("nrow(predictors)"), RTempField,
                R.parseEval("colnames(predictors)"));
      impl_->chemistry->getField().update(predictions_field);
      st.getChemistryField().update(predictions_field);

      return Rcpp::as<std::vector<int>>(R.parseEval("validity_vector"));
    });

    ai_hook->setTrainFunction([this](SimulationState &st,
                                     const std::vector<std::string> &) {
      RInsidePOET &R = RInsidePOET::getInstance();
      R["TMP"] = Rcpp::wrap(impl_->chemistry->getField().AsVector());
      R["TMP_PROPS"] = Rcpp::wrap(impl_->chemistry->getField().GetProps());
      R.parseEval(std::string(
          "targets <- setNames(data.frame(matrix(TMP, nrow=" +
          std::to_string(impl_->chemistry->getField().GetRequestedVecSize()) +
          ")), TMP_PROPS)"));
      R.parseEval("targets <- targets[ai_surrogate_species]");
      R.parseEval("target_scaled <- preprocess(targets)");
      R.parseEval("model <- training_step(model, predictors_scaled, "
                  "target_scaled, validity_vector)");
    });

    impl_->loop->registerHook(ai_hook);
  }

  // IterationEnd hook for output
  class IterationEndOutputHook : public ISimulationHook {
  public:
    IterationEndOutputHook(Impl &impl, const RuntimeParameters &params)
        : impl_(impl), params_(params) {}

    void onEvent(SimulationEvent event, const IterationContext &ctx,
                 SimulationState &st) override {
      if (event != SimulationEvent::ITERATION_END) {
        return;
      }

      RInsidePOET &R = RInsidePOET::getInstance();
      const Field &trans = st.getTransportField();
      const Field &chem = st.getChemistryField();

      if (params_.as_rds || params_.as_qs) {
        R["TMP"] = Rcpp::wrap(trans.AsVector());
        R["TMP_PROPS"] = Rcpp::wrap(trans.GetProps());
        R.parseEval(std::string(
            "state_T <- setNames(data.frame(matrix(TMP, nrow=" +
            std::to_string(trans.GetRequestedVecSize()) + ")), TMP_PROPS)"));

        R["TMP"] = Rcpp::wrap(chem.AsVector());
        R["TMP_PROPS"] = Rcpp::wrap(chem.GetProps());
        R.parseEval(std::string(
            "state_C <- setNames(data.frame(matrix(TMP, nrow=" +
            std::to_string(chem.GetRequestedVecSize()) + ")), TMP_PROPS)"));
        R["totaltime"] = MPI_Wtime() - impl_.sim_start_t;
        R["setup"] = *impl_.rt_setup;
        R.parseEval("setup <- master_iteration_end(setup, state_T, state_C)");
        *impl_.rt_setup = R["setup"];
      }

      // Sync chemistry back to transport for the next iteration's transport phase
      st.syncChemistryToTransport();
      impl_.diffusion->getField().update(st.getTransportField());

      // Checkpoint export
      if (params_.checkpoint_interval > 0 &&
          ctx.iteration % params_.checkpoint_interval == 0) {
        std::string chk_path = params_.out_dir + "/checkpoint_" +
                               std::to_string(ctx.iteration) + ".hdf5";
        MSG("Writing checkpoint to " + chk_path);
        Checkpoint_s chk{
            .chemField = const_cast<Field &>(chem),
            .transField = const_cast<Field &>(trans),
            .iteration = ctx.iteration,
            .simTime = ctx.current_time};
        write_checkpoint(chk_path, chk);
      }

      // Snapshot / final HDF5 and XDMF output
      bool write_snapshot =
          params_.shouldStoreIteration(ctx.iteration, ctx.max_iterations);
      if (params_.snapshot_interval > 0 &&
          ctx.iteration % params_.snapshot_interval == 0) {
        write_snapshot = true;
      }

      if (write_snapshot && impl_.h5_writer && impl_.xdmf_writer) {
        impl_.h5_writer->addIteration(ctx.iteration, ctx.current_time, trans, chem);

        std::vector<std::string> all_species = trans.GetProps();
        for (const auto &p : chem.GetProps()) {
          if (std::find(all_species.begin(), all_species.end(), p) == all_species.end()) {
            all_species.push_back(p);
          }
        }
        impl_.xdmf_writer->addIteration(ctx.iteration, ctx.current_time,
                                        all_species, impl_.n_rows, impl_.n_cols);
      }

      MSG("End of *coupling* iteration " + std::to_string(ctx.iteration) + "/" +
          std::to_string(ctx.max_iterations));
    }

  private:
    Impl &impl_;
    const RuntimeParameters &params_;
  };

  impl_->loop->registerHook(SimulationEvent::ITERATION_END,
                            std::make_shared<IterationEndOutputHook>(*impl_, params_));
}

void SimulationMaster::run() {
  if (params_.print_progress && impl_->chemistry) {
    impl_->chemistry->setProgressBarPrintout(true);
  }

  impl_->sim_start_t = MPI_Wtime();
  impl_->loop->run(params_.timesteps, *impl_->state, impl_->start_iter,
                   impl_->initial_sim_time);
  impl_->total_sim_time = MPI_Wtime() - impl_->sim_start_t;
}

void SimulationMaster::finalize() {
  RInsidePOET &R = RInsidePOET::getInstance();

  const std::vector<double> worker_idle =
      impl_->chemistry->GetWorkerIdleTimings();
  const std::vector<double> worker_phreeqc =
      impl_->chemistry->GetWorkerPhreeqcTimings();

  Rcpp::List chem_profiling;
  chem_profiling["simtime"] = impl_->chemistry->GetChemistryTime();
  chem_profiling["loop"] = impl_->chemistry->GetMasterLoopTime();
  chem_profiling["sequential"] = impl_->chemistry->GetMasterSequentialTime();
  chem_profiling["idle_master"] = impl_->chemistry->GetMasterIdleTime();
  chem_profiling["idle_worker"] = Rcpp::wrap(worker_idle);
  chem_profiling["phreeqc_time"] = Rcpp::wrap(worker_phreeqc);

  Rcpp::List diffusion_profiling;
  diffusion_profiling["simtime"] = impl_->diffusion->getTransportTime();

  if (params_.use_dht) {
    chem_profiling["dht_hits"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerDHTHits());
    chem_profiling["dht_evictions"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerDHTEvictions());
    chem_profiling["dht_get_time"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerDHTGetTimings());
    chem_profiling["dht_fill_time"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerDHTFillTimings());
  }

  if (params_.use_interp) {
    chem_profiling["interp_w"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerInterpolationWriteTimings());
    chem_profiling["interp_r"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerInterpolationReadTimings());
    chem_profiling["interp_g"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerInterpolationGatherTimings());
    chem_profiling["interp_fc"] = Rcpp::wrap(
        impl_->chemistry->GetWorkerInterpolationFunctionCallTimings());
    chem_profiling["interp_calls"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerInterpolationCalls());
    chem_profiling["interp_cached"] =
        Rcpp::wrap(impl_->chemistry->GetWorkerPHTCacheHits());
  }

  Rcpp::List profiling;
  profiling["simtime"] = impl_->total_sim_time;
  profiling["chemistry"] = chem_profiling;
  profiling["diffusion"] = diffusion_profiling;

  impl_->chemistry->MasterLoopBreak();

  if (impl_->xdmf_writer) {
    try {
      impl_->xdmf_writer->save();
      MSG("Saved XDMF metadata to " + params_.out_dir + "/output.xdmf");
    } catch (const std::exception &e) {
      ERRMSG("Failed to save XDMF file: " + std::string(e.what()));
    }
  }

  if (impl_->h5_writer) {
    try {
      impl_->h5_writer->writeTimings(
          impl_->total_sim_time, impl_->chemistry->GetChemistryTime(),
          impl_->diffusion->getTransportTime(), worker_idle, worker_phreeqc);
      MSG("Saved simulation results and timings to " + params_.out_dir +
          "/output.h5");
    } catch (const std::exception &e) {
      ERRMSG("Failed to write timings to HDF5: " + std::string(e.what()));
    }
  }

  if (params_.as_rds || params_.as_qs) {
    R["profiling"] = profiling;
    R["setup"] = *impl_->rt_setup;
    R["setup$out_ext"] = params_.out_ext;

    std::string r_vis_code = "SaveRObj(x = profiling, path = paste0(out_dir, "
                             "'/timings.', setup$out_ext));";
    R.parseEval(r_vis_code);

    MSG("Done! Results are stored as R objects into <" + params_.out_dir +
        "/timings." + params_.out_ext);
  } else if (impl_->h5_writer && impl_->xdmf_writer) {
    MSG("Done! Results are stored in HDF5/XDMF format into <" +
        params_.out_dir + "/output.h5> and <" + params_.out_dir +
        "/output.xdmf>");
  } else {
    ERRMSG("Failed to store HDF5/XDMF results: writers were not initialized.");
  }
}

} // namespace poet
