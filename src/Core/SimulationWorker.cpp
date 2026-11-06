#include "SimulationWorker.hpp"

#include "Base/RInsidePOET.hpp"
#include "Chemistry/ChemistryWorker.hpp"
#include "Core/SurrogateSetupHelper.hpp"
#include "Init/InitialList.hpp"

#include <memory>

namespace poet {

struct SimulationWorker::Impl {
  std::unique_ptr<InitialList> init_list;
  std::unique_ptr<ChemistryWorker> chemistry;
};

SimulationWorker::SimulationWorker(MPI_Comm comm)
    : comm_(comm), impl_(std::make_unique<Impl>()) {}

SimulationWorker::~SimulationWorker() = default;

void SimulationWorker::initialize(const RuntimeParameters &params) {
  params_ = params;
  RInsidePOET &R = RInsidePOET::getInstance();

  bool is_hdf5_init = (params.init_file.rfind(".h5") != std::string::npos ||
                       params.init_file.rfind(".hdf5") != std::string::npos);

  impl_->init_list = std::make_unique<InitialList>(R);
  if (is_hdf5_init) {
    impl_->init_list->importHDF5(params.init_file, true /* is_worker = true */);
  } else {
    impl_->init_list->importList(params.init_params, true /* is_worker = true */);
  }

  MPI_Barrier(comm_);

  impl_->chemistry = std::make_unique<ChemistryWorker>(comm_);
  impl_->chemistry->initialize(impl_->init_list->getChemistryInit());

  Field dummy_grid;
  const SurrogateSetup surr_setup = {
      detail::bcastSpeciesNames(dummy_grid, 0, comm_),
      detail::bcastBaseTotals(dummy_grid, 0, comm_),
      detail::bcastHasID(dummy_grid, 0, comm_),
      params.use_dht,
      params.dht_size,
      params.dht_snaps,
      params.out_dir,
      params.use_interp,
      params.interp_bucket_entries,
      params.interp_size,
      params.interp_min_entries,
      params.use_ai_surrogate};

  impl_->chemistry->setupSurrogates(surr_setup);
}

void SimulationWorker::run() {
  if (impl_->chemistry) {
    impl_->chemistry->runLoop();
  }
}

} // namespace poet
