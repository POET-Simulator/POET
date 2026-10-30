#include "ChemistryWorker.hpp"

#include "Base/RInsidePOET.hpp"
#include "Chemistry/Surrogates/DHT/DhtCache.hpp"
#include "Chemistry/Surrogates/PHT/PhtCache.hpp"
#include "Chemistry/Surrogates/SurrogatePipeline.hpp"
#include "PhreeqcMatrix.hpp"
#include "PhreeqcRunner.hpp"
#include "WorkDispatcher.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mpi.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace poet {

namespace {

inline std::vector<std::int32_t>
parseDHTSpecies(const NamedVector<std::uint32_t> &key_species,
                const std::vector<std::string> &to_compare) {
  std::vector<int32_t> species_indices;
  species_indices.reserve(key_species.size());

  for (const auto &species : key_species.getNames()) {
    auto it = std::find(to_compare.begin(), to_compare.end(), species);
    if (it == to_compare.end()) {
      species_indices.push_back(-1);
      continue;
    }
    species_indices.push_back(static_cast<int32_t>(it - to_compare.begin()));
  }

  return species_indices;
}

} // namespace

struct ChemistryWorker::Impl {
  MPI_Comm comm_{MPI_COMM_WORLD};
  int comm_rank_{0};
  int comm_size_{1};

  uint32_t prop_count_{0};
  uint32_t n_cells_{0};
  std::vector<std::string> prop_names_;
  std::array<double, 2> base_totals_{0.0, 0.0};
  std::vector<int> ai_validity_;

  bool dht_enabled_{false};
  bool interp_enabled_{false};
  bool ai_surrogate_enabled_{false};
  int dht_snaps_type_{DHT_SNAPS_DISABLED};
  std::string dht_file_out_dir_;
  uint8_t file_pad_{1};

  WorkerTimings timings_;
  std::vector<uint32_t> dht_hits_;
  std::vector<uint32_t> dht_evictions_;
  std::vector<uint32_t> interp_calls_;

  std::unique_ptr<PhreeqcRunner> pqc_runner_;
  std::shared_ptr<DhtCache> dht_;
  std::shared_ptr<PhtCache> pht_;
  std::unique_ptr<SurrogatePipeline> surrogates_;
  std::unique_ptr<InitialList::ChemistryInit> params_;

  explicit Impl(MPI_Comm comm) : comm_(comm) {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (initialized) {
      MPI_Comm_rank(comm_, &comm_rank_);
      MPI_Comm_size(comm_, &comm_size_);
    }
  }

  ~Impl() = default;

  void initializeDHT(uint32_t size_mb,
                     const NamedVector<std::uint32_t> &key_species,
                     bool has_het_ids) {
    constexpr uint32_t MB_FACTOR = 1E6;
    MPI_Comm dht_comm;
    MPI_Comm_split(comm_, 1, comm_rank_, &dht_comm);

    auto map_copy = key_species;
    if (key_species.empty()) {
      std::vector<std::uint32_t> default_signif(prop_count_, 5);
      map_copy = NamedVector<std::uint32_t>(prop_names_, default_signif);
    }

    KeyBuilder key_builder(map_copy.getNames(), prop_names_,
                           map_copy.getValues(), base_totals_, has_het_ids);

    RateTransformer rate_transformer(key_builder.getKeyIndices(), prop_count_,
                                     interp_enabled_);

    const std::uint64_t dht_size =
        static_cast<std::uint64_t>(size_mb) * MB_FACTOR;

    dht_ = std::make_shared<DhtCache>(
        dht_comm, dht_size, std::move(key_builder), std::move(rate_transformer),
        prop_count_, prop_names_, params_->hooks);
  }

  void initializeInterp(uint32_t bucket_size, uint32_t size_mb,
                        uint32_t min_entries,
                        const NamedVector<std::uint32_t> &key_species) {
    if (!dht_) {
      return;
    }
    constexpr uint32_t MB_FACTOR = 1E6;
    auto map_copy = key_species;

    if (key_species.empty()) {
      const auto &key_names = dht_->getKeyBuilder().getKeySpecies();
      const auto &key_signifs = dht_->getKeyBuilder().getSignifVector();
      std::vector<std::uint32_t> coarse_signifs(key_signifs.size());
      for (std::size_t i = 0; i < key_signifs.size(); i++) {
        const std::uint32_t signif =
            (key_signifs[i] > PhtCache::COARSE_DIFF)
                ? (key_signifs[i] - PhtCache::COARSE_DIFF)
                : 0;
        coarse_signifs[i] = signif;
      }
      map_copy = NamedVector<std::uint32_t>(key_names, coarse_signifs);
    }

    auto pht_key_indices =
        parseDHTSpecies(map_copy, dht_->getKeyBuilder().getKeySpecies());
    const auto &dht_key_indices = dht_->getKeyBuilder().getKeyIndices();

    const std::uint64_t pht_size =
        static_cast<std::uint64_t>(size_mb) * MB_FACTOR;

    pht_ = std::make_shared<PhtCache>(
        bucket_size, pht_size, min_entries, dht_->getDHTObject(), map_copy,
        pht_key_indices, dht_key_indices, prop_names_, params_->hooks,
        dht_->getCommunicator());
  }

  void workerProcessPkgs(uint32_t &iteration) {
    MPI_Status probe_status;
    bool loop = true;

    MPI_Barrier(comm_);

    while (loop) {
      double idle_a = MPI_Wtime();
      MPI_Probe(0, MPI_ANY_TAG, comm_, &probe_status);
      double idle_b = MPI_Wtime();

      switch (probe_status.MPI_TAG) {
      case LOOP_WORK: {
        timings_.idle_t += idle_b - idle_a;
        int count = 0;
        MPI_Get_count(&probe_status, MPI_DOUBLE, &count);
        workerDoWork(probe_status, count);
        break;
      }
      case LOOP_END: {
        workerPostIter(probe_status, iteration);
        iteration++;
        loop = false;
        break;
      }
      default:
        break;
      }
    }
  }

  void workerDoWork(MPI_Status & /* probe_status */, int double_count) {
    int count = double_count;
    std::vector<double> mpi_buffer(count);

    MPI_Recv(mpi_buffer.data(), count, MPI_DOUBLE, 0, LOOP_WORK, comm_,
             MPI_STATUS_IGNORE);

    WorkPackageMetadata meta;
    std::vector<std::vector<double>> cells;
    if (!WorkDispatcher::unpackBuffer(mpi_buffer, prop_count_, cells, meta)) {
      throw std::runtime_error("Worker failed to unpack work package buffer");
    }

    double dt = meta.dt;
    double current_sim_time = meta.sim_time;
    uint32_t wp_start_index = meta.start_index;

    WorkPackage s_curr_wp(meta.wp_size);
    s_curr_wp.input = std::move(cells);

    if (surrogates_) {
      double dht_get_start = MPI_Wtime();
      surrogates_->evaluatePackage(s_curr_wp, dt);
      double dht_get_end = MPI_Wtime();
      timings_.dht_get += dht_get_end - dht_get_start;
    }

    if (ai_surrogate_enabled_) {
      for (std::size_t i = 0; i < s_curr_wp.size; i++) {
        if (wp_start_index + i < ai_validity_.size() &&
            ai_validity_[wp_start_index + i] == 1) {
          s_curr_wp.mapping[i] = CHEM_AISURR;
        }
      }
    }

    double phreeqc_time_start = MPI_Wtime();
    workerRunWorkPackage(s_curr_wp, current_sim_time, dt);
    double phreeqc_time_end = MPI_Wtime();

    for (std::size_t wp_i = 0; wp_i < s_curr_wp.size; wp_i++) {
      std::copy(s_curr_wp.output[wp_i].begin(), s_curr_wp.output[wp_i].end(),
                mpi_buffer.begin() + prop_count_ * wp_i);
    }

    MPI_Request send_req;
    const int result_count = static_cast<int>(s_curr_wp.size * prop_count_);
    MPI_Isend(mpi_buffer.data(), result_count, MPI_DOUBLE, 0, LOOP_WORK,
              comm_, &send_req);

    if (surrogates_) {
      double dht_fill_start = MPI_Wtime();
      surrogates_->commitPackage(s_curr_wp, dt);
      double dht_fill_end = MPI_Wtime();
      timings_.dht_fill += dht_fill_end - dht_fill_start;
    }

    timings_.phreeqc_t += phreeqc_time_end - phreeqc_time_start;

    MPI_Wait(&send_req, MPI_STATUS_IGNORE);
  }

  void workerRunWorkPackage(WorkPackage &work_package,
                            double /* dSimTime */, double dTimestep) {
    std::vector<std::vector<double>> inout_chem = work_package.input;
    std::vector<std::size_t> to_ignore;

    for (std::size_t wp_id = 0; wp_id < work_package.size; wp_id++) {
      if (work_package.mapping[wp_id] != CHEM_PQC) {
        to_ignore.push_back(wp_id);
      }
    }

    if (pqc_runner_) {
      pqc_runner_->run(inout_chem, dTimestep, to_ignore);
    }

    for (std::size_t wp_id = 0; wp_id < work_package.size; wp_id++) {
      if (work_package.mapping[wp_id] == CHEM_PQC) {
        work_package.output[wp_id] = inout_chem[wp_id];
      }
    }
  }

  void workerPostIter(MPI_Status & /* probe_status */, uint32_t iteration) {
    MPI_Recv(nullptr, 0, MPI_DOUBLE, 0, LOOP_END, comm_, MPI_STATUS_IGNORE);

    if (dht_enabled_ && dht_) {
      dht_hits_.push_back(static_cast<uint32_t>(dht_->getHits()));
      dht_evictions_.push_back(static_cast<uint32_t>(dht_->getEvictions()));
      dht_->resetCounter();

      if (dht_snaps_type_ == DHT_SNAPS_ITEREND) {
        workerWriteDHTDump(iteration);
      }
    }

    if (interp_enabled_ && pht_) {
      std::stringstream out;
      interp_calls_.push_back(pht_->getInterpolationCount());
      pht_->resetCounter();
      if (pht_->getDHTObject()) {
        DHT_print_statistics(pht_->getDHTObject());
      }
      if (dht_snaps_type_ == DHT_SNAPS_ITEREND) {
        out << dht_file_out_dir_ << "/iter_" << std::setfill('0')
            << std::setw(file_pad_) << iteration << ".pht";
        if (pht_->getDHTObject()) {
          DHT_to_file(pht_->getDHTObject(), out.str().c_str());
        }
      }

      if (pht_->getDHTObject()) {
        const auto max_mean_idx =
            DHT_get_used_idx_factor(pht_->getDHTObject(), 1);

        if (max_mean_idx >= 2) {
          DHT_flush(pht_->getDHTObject());
          if (dht_ && dht_->getDHTObject()) {
            DHT_flush(dht_->getDHTObject());
          }
          if (comm_rank_ == 2) {
            std::cout << "Flushed both DHT and PHT!\n\n";
          }
        }
      }
    }

    RInsidePOET::getInstance().parseEvalQ("gc()");
  }

  void workerPostSim(uint32_t iteration) {
    if (dht_enabled_ && dht_snaps_type_ >= DHT_SNAPS_ITEREND) {
      workerWriteDHTDump(iteration);
    }
    if (interp_enabled_ && dht_snaps_type_ >= DHT_SNAPS_ITEREND && pht_ &&
        pht_->getDHTObject()) {
      std::stringstream out;
      out << dht_file_out_dir_ << "/iter_" << std::setfill('0')
          << std::setw(file_pad_) << iteration << ".pht";
      DHT_to_file(pht_->getDHTObject(), out.str().c_str());
    }
  }

  void workerWriteDHTDump(uint32_t iteration) {
    if (!dht_) {
      return;
    }
    std::stringstream out;
    out << dht_file_out_dir_ << "/iter_" << std::setfill('0')
        << std::setw(file_pad_) << iteration << ".dht";
    int res = dht_->tableToFile(out.str());
    if (res != DHT_SUCCESS && comm_rank_ == 2) {
      std::cerr
          << "CPP: Worker: Error in writing current state of DHT to file.\n";
    } else if (comm_rank_ == 2) {
      std::cout << "CPP: Worker: Successfully written DHT to file " << out.str()
                << "\n";
    }
  }

  void workerPerfToMaster(int type) {
    switch (type) {
    case WORKER_PHREEQC:
      MPI_Gather(&timings_.phreeqc_t, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0,
                 comm_);
      break;
    case WORKER_DHT_GET:
      MPI_Gather(&timings_.dht_get, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0,
                 comm_);
      break;
    case WORKER_DHT_FILL:
      MPI_Gather(&timings_.dht_fill, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0,
                 comm_);
      break;
    case WORKER_IDLE:
      MPI_Gather(&timings_.idle_t, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0,
                 comm_);
      break;
    case WORKER_IP_WRITE: {
      double val = pht_ ? pht_->getPHTWriteTime() : 0.0;
      MPI_Gather(&val, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, comm_);
      break;
    }
    case WORKER_IP_READ: {
      double val = pht_ ? pht_->getPHTReadTime() : 0.0;
      MPI_Gather(&val, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, comm_);
      break;
    }
    case WORKER_IP_GATHER: {
      double val = pht_ ? pht_->getDHTGatherTime() : 0.0;
      MPI_Gather(&val, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, comm_);
      break;
    }
    case WORKER_IP_FCALL: {
      double val = pht_ ? pht_->getInterpolationTime() : 0.0;
      MPI_Gather(&val, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, comm_);
      break;
    }
    default:
      throw std::runtime_error("Unknown perf type in master message.");
    }
  }

  void workerMetricsToMaster(int type) {
    if (!dht_) {
      return;
    }
    MPI_Comm worker_comm = dht_->getCommunicator();
    int worker_rank = 0;
    MPI_Comm_rank(worker_comm, &worker_rank);

    auto reduce_and_send = [worker_rank, worker_comm,
                            this](std::vector<std::uint32_t> &send_buffer,
                                  int tag) {
      std::vector<uint32_t> to_master(send_buffer.size());
      MPI_Reduce(send_buffer.data(), to_master.data(),
                 static_cast<int>(send_buffer.size()), MPI_UINT32_T, MPI_SUM, 0,
                 worker_comm);

      if (worker_rank == 0) {
        MPI_Send(to_master.data(), static_cast<int>(to_master.size()),
                 MPI_UINT32_T, 0, tag, comm_);
      }
    };

    switch (type) {
    case WORKER_DHT_HITS:
      reduce_and_send(dht_hits_, WORKER_DHT_HITS);
      break;
    case WORKER_DHT_EVICTIONS:
      reduce_and_send(dht_evictions_, WORKER_DHT_EVICTIONS);
      break;
    case WORKER_IP_CALLS:
      reduce_and_send(interp_calls_, WORKER_IP_CALLS);
      break;
    case WORKER_PHT_HITS: {
      std::vector<std::uint32_t> input =
          pht_ ? pht_->getLocalCacheHits() : std::vector<uint32_t>{};
      reduce_and_send(input, WORKER_PHT_HITS);
      break;
    }
    default:
      throw std::runtime_error("Unknown metrics type in master message.");
    }
  }
};

ChemistryWorker::ChemistryWorker(MPI_Comm comm)
    : comm_(comm), impl_(std::make_unique<Impl>(comm)) {}

ChemistryWorker::~ChemistryWorker() = default;

void ChemistryWorker::initialize(
    const InitialList::ChemistryInit &chem_params) {
  impl_->params_ = std::make_unique<InitialList::ChemistryInit>(chem_params);
  impl_->n_cells_ = chem_params.total_grid_cells;

  PhreeqcMatrix pqc_mat(chem_params.database, chem_params.pqc_script,
                        chem_params.with_h0_o0, chem_params.with_redox);
  impl_->pqc_runner_ =
      std::make_unique<PhreeqcRunner>(pqc_mat.subset(chem_params.pqc_ids));
}

void ChemistryWorker::setupSurrogates(const SurrogateSetup &setup) {
  impl_->prop_names_ = setup.prop_names;
  impl_->prop_count_ = static_cast<uint32_t>(setup.prop_names.size());
  impl_->dht_enabled_ = setup.dht_enabled;
  impl_->interp_enabled_ = setup.interp_enabled;
  impl_->ai_surrogate_enabled_ = setup.ai_surrogate_enabled;
  impl_->base_totals_ = setup.base_totals;
  impl_->dht_snaps_type_ = setup.dht_snaps;
  impl_->dht_file_out_dir_ = setup.dht_out_dir;

  if (impl_->dht_enabled_ || impl_->interp_enabled_) {
    impl_->initializeDHT(setup.dht_size_mb, impl_->params_->dht_species,
                         setup.has_het_ids);
  }

  if (impl_->interp_enabled_) {
    impl_->initializeInterp(setup.interp_bucket_size, setup.interp_size_mb,
                            setup.interp_min_entries,
                            impl_->params_->interp_species);
  }

  impl_->surrogates_ = std::make_unique<SurrogatePipeline>(
      (impl_->dht_enabled_ || impl_->interp_enabled_) ? impl_->dht_ : nullptr,
      impl_->interp_enabled_ ? impl_->pht_ : nullptr, nullptr,
      impl_->dht_enabled_);
}

void ChemistryWorker::runLoop() {
  uint32_t iteration = 1;
  bool loop = true;

  while (loop) {
    int func_type = 0;
    MPI_Bcast(&func_type, 1, MPI_INT, 0, comm_);

    switch (func_type) {
    case CHEM_FIELD_INIT: {
      MPI_Bcast(&impl_->prop_count_, 1, MPI_UINT32_T, 0, comm_);
      if (impl_->ai_surrogate_enabled_) {
        impl_->ai_validity_.resize(impl_->n_cells_);
      }
      break;
    }
    case CHEM_AI_BCAST_VALIDITY: {
      if (impl_->ai_validity_.empty()) {
        impl_->ai_validity_.resize(impl_->n_cells_);
      }
      MPI_Bcast(impl_->ai_validity_.data(), static_cast<int>(impl_->n_cells_),
                MPI_INT, 0, comm_);
      break;
    }
    case CHEM_WORK_LOOP: {
      impl_->workerProcessPkgs(iteration);
      break;
    }
    case CHEM_PERF: {
      int type = 0;
      MPI_Bcast(&type, 1, MPI_INT, 0, comm_);
      if (type < WORKER_DHT_HITS) {
        impl_->workerPerfToMaster(type);
      } else {
        impl_->workerMetricsToMaster(type);
      }
      break;
    }
    case CHEM_BREAK_MAIN_LOOP: {
      impl_->workerPostSim(iteration);
      loop = false;
      break;
    }
    default:
      throw std::runtime_error("Worker received unknown tag from master: " +
                               std::to_string(func_type));
    }
  }
}

void ChemistryWorker::setPropertyCount(uint32_t prop_count) {
  impl_->prop_count_ = prop_count;
}

uint32_t ChemistryWorker::getPropertyCount() const {
  return impl_->prop_count_;
}

void ChemistryWorker::setCellCount(uint32_t n_cells) {
  impl_->n_cells_ = n_cells;
}

uint32_t ChemistryWorker::getCellCount() const {
  return impl_->n_cells_;
}

void ChemistryWorker::setAiValidityVector(const std::vector<int> &validity) {
  impl_->ai_validity_ = validity;
}

const std::vector<int> &ChemistryWorker::getAiValidityVector() const {
  return impl_->ai_validity_;
}

const WorkerTimings &ChemistryWorker::getTimings() const {
  return impl_->timings_;
}

WorkerTimings &ChemistryWorker::getTimings() {
  return impl_->timings_;
}

} // namespace poet
