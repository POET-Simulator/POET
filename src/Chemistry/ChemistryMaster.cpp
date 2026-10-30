#include "ChemistryMaster.hpp"
#include "WorkDispatcher.hpp"

#include <iostream>
#include <memory>
#include <mpi.h>
#include <vector>

namespace poet {

struct ChemistryMaster::Impl {
  MPI_Comm comm_{MPI_COMM_WORLD};
  int comm_rank_{0};
  int comm_size_{1};

  uint32_t wp_size_{100};
  uint32_t n_cells_{0};
  uint32_t prop_count_{0};

  Field chem_field_;
  std::unique_ptr<InitialList::ChemistryInit> params_;
  std::unique_ptr<WorkDispatcher> dispatcher_;

  std::vector<int> ai_surrogate_validity_vector_;
  bool ai_surrogate_enabled_{false};
  bool dht_enabled_{false};
  bool interp_enabled_{false};
  bool print_progressbar_{false};

  double chem_t_{0.0};
  double idle_t_{0.0};
  double seq_t_{0.0};
  double send_recv_t_{0.0};
  double simtime_{0.0};
  uint32_t iteration_{1};

  Impl(uint32_t wp_size, const InitialList::ChemistryInit &chem_params,
       MPI_Comm comm)
      : comm_(comm), wp_size_(wp_size),
        params_(std::make_unique<InitialList::ChemistryInit>(chem_params)),
        dispatcher_(std::make_unique<WorkDispatcher>(wp_size, comm)) {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (initialized) {
      MPI_Comm_rank(comm_, &comm_rank_);
      MPI_Comm_size(comm_, &comm_size_);
    }
    n_cells_ = chem_params.total_grid_cells;
  }

  std::vector<double> gatherWorkerTimings(int type) const {
    int perf_cmd = CHEM_PERF;
    MPI_Bcast(&perf_cmd, 1, MPI_INT, 0, comm_);
    MPI_Bcast(&type, 1, MPI_INT, 0, comm_);

    double dummy = 0.0;
    std::vector<double> timings(comm_size_);
    MPI_Gather(&dummy, 1, MPI_DOUBLE, timings.data(), 1, MPI_DOUBLE, 0, comm_);
    if (!timings.empty()) {
      timings.erase(timings.begin());
    }
    return timings;
  }

  std::vector<uint32_t> gatherWorkerMetrics(int type) const {
    int perf_cmd = CHEM_PERF;
    MPI_Bcast(&perf_cmd, 1, MPI_INT, 0, comm_);
    MPI_Bcast(&type, 1, MPI_INT, 0, comm_);

    MPI_Status probe;
    MPI_Probe(MPI_ANY_SOURCE, type, comm_, &probe);
    int count = 0;
    MPI_Get_count(&probe, MPI_UINT32_T, &count);

    std::vector<uint32_t> ret(count);
    MPI_Recv(ret.data(), count, MPI_UINT32_T, probe.MPI_SOURCE, type, comm_,
             MPI_STATUS_IGNORE);
    return ret;
  }
};

ChemistryMaster::ChemistryMaster(uint32_t wp_size,
                                 const InitialList::ChemistryInit &chem_params,
                                 MPI_Comm communicator)
    : comm_(communicator),
      impl_(std::make_unique<Impl>(wp_size, chem_params, communicator)) {}

ChemistryMaster::~ChemistryMaster() = default;

void ChemistryMaster::masterSetField(Field field) {
  impl_->chem_field_ = field;
  impl_->prop_count_ = static_cast<uint32_t>(field.GetProps().size());

  int ftype = CHEM_FIELD_INIT;
  MPI_Bcast(&ftype, 1, MPI_INT, 0, comm_);
  MPI_Bcast(&impl_->prop_count_, 1, MPI_UINT32_T, 0, comm_);
}

void ChemistryMaster::masterEnableSurrogates(const SurrogateSetup &setup) {
  impl_->dht_enabled_ = setup.dht_enabled;
  impl_->interp_enabled_ = setup.interp_enabled;
  impl_->ai_surrogate_enabled_ = setup.ai_surrogate_enabled;

  if (impl_->dht_enabled_ || impl_->interp_enabled_) {
    MPI_Comm dht_comm;
    MPI_Comm_split(comm_, MPI_UNDEFINED, impl_->comm_rank_, &dht_comm);
  }
}

void ChemistryMaster::simulate(double dt) {
  double start_t = MPI_Wtime();

  if (impl_->ai_surrogate_enabled_) {
    int ftype = CHEM_AI_BCAST_VALIDITY;
    MPI_Bcast(&ftype, 1, MPI_INT, 0, comm_);

    const auto wp_sizes = WorkDispatcher::calculatePackageSizes(
        impl_->n_cells_, impl_->wp_size_);
    auto shuffled_validity = WorkDispatcher::shuffleVector(
        impl_->ai_surrogate_validity_vector_, impl_->n_cells_,
        static_cast<uint32_t>(wp_sizes.size()));
    MPI_Bcast(shuffled_validity.data(), static_cast<int>(impl_->n_cells_),
              MPI_INT, 0, comm_);
  }

  int ftype = CHEM_WORK_LOOP;
  MPI_Bcast(&ftype, 1, MPI_INT, 0, comm_);

  MPI_Barrier(comm_);

  DispatchTimings timings = impl_->dispatcher_->dispatch(
      impl_->chem_field_, dt, impl_->iteration_, impl_->simtime_,
      impl_->print_progressbar_);

  impl_->idle_t_ += timings.idle_time;
  impl_->seq_t_ += timings.sequential_time;
  impl_->send_recv_t_ += timings.send_recv_time;

  impl_->simtime_ += dt;
  impl_->iteration_++;

  double end_t = MPI_Wtime();
  impl_->chem_t_ += end_t - start_t;
}

Field &ChemistryMaster::getField() {
  return impl_->chem_field_;
}

const Field &ChemistryMaster::getField() const {
  return impl_->chem_field_;
}

void ChemistryMaster::setProgressBarPrintout(bool enabled) {
  impl_->print_progressbar_ = enabled;
}

void ChemistryMaster::set_ai_surrogate_validity_vector(
    std::vector<int> r_vector) {
  impl_->ai_surrogate_validity_vector_ = std::move(r_vector);
}

void ChemistryMaster::MasterLoopBreak() {
  int type = CHEM_BREAK_MAIN_LOOP;
  MPI_Bcast(&type, 1, MPI_INT, 0, comm_);
}

double ChemistryMaster::GetChemistryTime() const {
  return impl_->chem_t_;
}

double ChemistryMaster::GetMasterIdleTime() const {
  return impl_->idle_t_;
}

double ChemistryMaster::GetMasterSequentialTime() const {
  return impl_->seq_t_;
}

double ChemistryMaster::GetMasterLoopTime() const {
  return impl_->send_recv_t_;
}

std::vector<double> ChemistryMaster::GetWorkerPhreeqcTimings() const {
  return impl_->gatherWorkerTimings(WORKER_PHREEQC);
}

std::vector<double> ChemistryMaster::GetWorkerDHTGetTimings() const {
  return impl_->gatherWorkerTimings(WORKER_DHT_GET);
}

std::vector<double> ChemistryMaster::GetWorkerDHTFillTimings() const {
  return impl_->gatherWorkerTimings(WORKER_DHT_FILL);
}

std::vector<double> ChemistryMaster::GetWorkerIdleTimings() const {
  return impl_->gatherWorkerTimings(WORKER_IDLE);
}

std::vector<uint32_t> ChemistryMaster::GetWorkerDHTHits() const {
  return impl_->gatherWorkerMetrics(WORKER_DHT_HITS);
}

std::vector<uint32_t> ChemistryMaster::GetWorkerDHTEvictions() const {
  return impl_->gatherWorkerMetrics(WORKER_DHT_EVICTIONS);
}

std::vector<uint32_t> ChemistryMaster::GetWorkerInterpolationCalls() const {
  return impl_->gatherWorkerMetrics(WORKER_IP_CALLS);
}

std::vector<double>
ChemistryMaster::GetWorkerInterpolationWriteTimings() const {
  return impl_->gatherWorkerTimings(WORKER_IP_WRITE);
}

std::vector<double> ChemistryMaster::GetWorkerInterpolationReadTimings() const {
  return impl_->gatherWorkerTimings(WORKER_IP_READ);
}

std::vector<double>
ChemistryMaster::GetWorkerInterpolationGatherTimings() const {
  return impl_->gatherWorkerTimings(WORKER_IP_GATHER);
}

std::vector<double>
ChemistryMaster::GetWorkerInterpolationFunctionCallTimings() const {
  return impl_->gatherWorkerTimings(WORKER_IP_FCALL);
}

std::vector<uint32_t> ChemistryMaster::GetWorkerPHTCacheHits() const {
  return impl_->gatherWorkerMetrics(WORKER_PHT_HITS);
}

} // namespace poet
