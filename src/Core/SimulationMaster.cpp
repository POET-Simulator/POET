#include "SimulationMaster.hpp"

#include "Base/Macros.hpp"
#include "Base/RInsidePOET.hpp"
#include "Chemistry/ChemistryModule.hpp"
#include "Chemistry/Surrogates/AiSurrogateHook.hpp"
#include "Core/ISimulationHook.hpp"
#include "Core/SimulationLoop.hpp"
#include "Core/SimulationState.hpp"
#include "Core/SurrogateSetupHelper.hpp"
#include "Init/InitialList.hpp"
#include "Transport/DiffusionModule.hpp"

#include <RInside.h>
#include <Rcpp.h>
#include <iostream>
#include <memory>

namespace poet {

struct SimulationMaster::Impl {
  std::unique_ptr<InitialList> init_list;
  std::unique_ptr<ChemistryModule> chemistry;
  std::unique_ptr<DiffusionModule> diffusion;
  std::unique_ptr<SimulationState> state;
  std::unique_ptr<SimulationLoop> loop;
  std::unique_ptr<Rcpp::List> rt_setup;
  poet::DEFunc master_init_R;
  poet::DEFunc master_iteration_end_R;
  poet::DEFunc SaveRObj_R;
  double sim_start_t{0.0};
  double total_sim_time{0.0};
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

  impl_->init_list = std::make_unique<InitialList>(R);
  impl_->init_list->importList(params.init_params,
                               false /* is_worker = false */);

  MSG("RInside initialized on master process");

  MPI_Barrier(comm_);

  impl_->chemistry = std::make_unique<ChemistryModule>(
      params.work_package_size, impl_->init_list->getChemistryInit(), comm_);

  Field grid = impl_->init_list->getInitialGrid();
  const ChemistryModule::SurrogateSetup surr_setup = {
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
    IterationEndOutputHook(Impl &impl) : impl_(impl) {}

    void onEvent(SimulationEvent event, const IterationContext &ctx,
                 SimulationState &st) override {
      if (event != SimulationEvent::ITERATION_END) {
        return;
      }

      RInsidePOET &R = RInsidePOET::getInstance();
      const Field &trans = st.getTransportField();
      const Field &chem = st.getChemistryField();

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

      // Sync chemistry back to transport for the next iteration's transport
      // phase
      st.syncChemistryToTransport();
      impl_.diffusion->getField().update(st.getTransportField());

      MSG("End of *coupling* iteration " + std::to_string(ctx.iteration) + "/" +
          std::to_string(ctx.max_iterations));
    }

  private:
    Impl &impl_;
  };

  impl_->loop->registerHook(SimulationEvent::ITERATION_END,
                            std::make_shared<IterationEndOutputHook>(*impl_));
}

void SimulationMaster::run() {
  if (params_.print_progress && impl_->chemistry) {
    impl_->chemistry->setProgressBarPrintout(true);
  }

  impl_->sim_start_t = MPI_Wtime();
  impl_->loop->run(params_.timesteps, *impl_->state);
  impl_->total_sim_time = MPI_Wtime() - impl_->sim_start_t;
}

void SimulationMaster::finalize() {
  RInsidePOET &R = RInsidePOET::getInstance();

  Rcpp::List chem_profiling;
  chem_profiling["simtime"] = impl_->chemistry->GetChemistryTime();
  chem_profiling["loop"] = impl_->chemistry->GetMasterLoopTime();
  chem_profiling["sequential"] = impl_->chemistry->GetMasterSequentialTime();
  chem_profiling["idle_master"] = impl_->chemistry->GetMasterIdleTime();
  chem_profiling["idle_worker"] =
      Rcpp::wrap(impl_->chemistry->GetWorkerIdleTimings());
  chem_profiling["phreeqc_time"] =
      Rcpp::wrap(impl_->chemistry->GetWorkerPhreeqcTimings());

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

  R["profiling"] = profiling;
  R["setup"] = *impl_->rt_setup;
  R["setup$out_ext"] = params_.out_ext;

  std::string r_vis_code = "SaveRObj(x = profiling, path = paste0(out_dir, "
                           "'/timings.', setup$out_ext));";
  R.parseEval(r_vis_code);

  MSG("Done! Results are stored as R objects into <" + params_.out_dir +
      "/timings." + params_.out_ext);
}

} // namespace poet
