#include "WorkDispatcher.hpp"

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <numeric>

namespace poet {

namespace {

struct WorkerInfo {
  char has_work{0};
  double *send_addr{nullptr};
};

inline void printProgressbar(int count_pkgs, int n_wp, int barWidth = 70) {
  double progress = static_cast<double>(count_pkgs + 1) / n_wp;
  std::cout << "[";
  int pos = static_cast<int>(barWidth * progress);
  for (int i = 0; i < barWidth; ++i) {
    if (i < pos)
      std::cout << "=";
    else if (i == pos)
      std::cout << ">";
    else
      std::cout << " ";
  }
  std::cout << "] " << static_cast<int>(progress * 100.0) << " %\r";
  std::cout.flush();
}

void sendPkgs(MPI_Comm comm, int comm_size, std::vector<WorkerInfo> &w_list,
              const double *&work_pointer, int &pkg_to_send, int &count_pkgs,
              int &free_workers, double dt, uint32_t iteration, double sim_time,
              uint32_t prop_count,
              const std::vector<uint32_t> &wp_sizes_vector) {
  for (int p = 0; p < comm_size - 1; p++) {
    if (w_list[p].has_work == 0 && pkg_to_send > 0) {
      const uint32_t local_wp_size = wp_sizes_vector[count_pkgs];
      const uint32_t wp_start_index = std::accumulate(
          wp_sizes_vector.begin(), wp_sizes_vector.begin() + count_pkgs, 0u);
      count_pkgs++;

      w_list[p].send_addr = const_cast<double *>(work_pointer);
      const uint32_t end_of_wp = local_wp_size * prop_count;

      WorkPackageMetadata meta;
      meta.wp_size = local_wp_size;
      meta.iteration = iteration;
      meta.dt = dt;
      meta.sim_time = sim_time;
      meta.start_index = wp_start_index;

      std::vector<double> send_buffer = WorkDispatcher::packBuffer(
          work_pointer, local_wp_size, prop_count, meta);

      work_pointer += end_of_wp;

      MPI_Send(send_buffer.data(), static_cast<int>(send_buffer.size()),
               MPI_DOUBLE, p + 1, LOOP_WORK, comm);

      w_list[p].has_work = 1;
      free_workers--;
      pkg_to_send -= 1;
    }
  }
}

void recvPkgs(MPI_Comm comm, std::vector<WorkerInfo> &w_list, int &pkg_to_recv,
              bool to_send, int &free_workers, double &idle_time) {
  int need_to_receive = 1;

  while (need_to_receive && pkg_to_recv > 0) {
    MPI_Status probe_status;
    if (to_send && free_workers > 0) {
      MPI_Iprobe(MPI_ANY_SOURCE, LOOP_WORK, comm, &need_to_receive,
                 &probe_status);
    } else {
      double idle_a = MPI_Wtime();
      MPI_Probe(MPI_ANY_SOURCE, LOOP_WORK, comm, &probe_status);
      double idle_b = MPI_Wtime();
      idle_time += idle_b - idle_a;
      need_to_receive = 1;
    }

    if (need_to_receive) {
      int p = probe_status.MPI_SOURCE;
      int size = 0;
      MPI_Get_count(&probe_status, MPI_DOUBLE, &size);
      MPI_Recv(w_list[p - 1].send_addr, size, MPI_DOUBLE, p, LOOP_WORK, comm,
               MPI_STATUS_IGNORE);
      w_list[p - 1].has_work = 0;
      pkg_to_recv -= 1;
      free_workers++;
    }
  }
}

} // namespace

WorkDispatcher::WorkDispatcher(uint32_t default_wp_size, MPI_Comm comm)
    : default_wp_size_(default_wp_size), comm_(comm) {}

std::vector<uint32_t>
WorkDispatcher::calculatePackageSizes(uint32_t total_cells,
                                      uint32_t target_wp_size, bool balance) {
  if (total_cells == 0) {
    return {};
  }
  if (target_wp_size == 0 || target_wp_size >= total_cells) {
    return {total_cells};
  }

  uint32_t num_pkgs = total_cells / target_wp_size;
  uint32_t remainder = total_cells % target_wp_size;

  if (!balance) {
    std::vector<uint32_t> sizes(num_pkgs, target_wp_size);
    if (remainder > 0) {
      sizes.push_back(remainder);
    }
    return sizes;
  }

  uint32_t n_packages = num_pkgs + (remainder > 0 ? 1 : 0);
  uint32_t base_size = total_cells / n_packages;
  uint32_t extra = total_cells % n_packages;

  std::vector<uint32_t> sizes(n_packages, base_size);
  for (uint32_t i = 0; i < extra; ++i) {
    sizes[i] += 1;
  }
  return sizes;
}

std::vector<double>
WorkDispatcher::shuffleField(const std::vector<double> &in_field,
                             uint32_t size_per_prop, uint32_t prop_count,
                             uint32_t wp_count) {
  if (in_field.empty() || wp_count == 0) {
    return in_field;
  }

  std::vector<double> out_buffer(in_field.size());
  uint32_t write_i = 0;
  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      for (uint32_t k = 0; k < prop_count; k++) {
        out_buffer[(write_i * prop_count) + k] =
            in_field[(k * size_per_prop) + j];
      }
      write_i++;
    }
  }
  return out_buffer;
}

void WorkDispatcher::unshuffleField(const std::vector<double> &in_buffer,
                                    uint32_t size_per_prop, uint32_t prop_count,
                                    uint32_t wp_count,
                                    std::vector<double> &out_field) {
  if (in_buffer.empty() || wp_count == 0) {
    out_field = in_buffer;
    return;
  }

  out_field.resize(in_buffer.size());
  uint32_t read_i = 0;

  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      for (uint32_t k = 0; k < prop_count; k++) {
        out_field[(k * size_per_prop) + j] =
            in_buffer[(read_i * prop_count) + k];
      }
      read_i++;
    }
  }
}

std::vector<int>
WorkDispatcher::shuffleVector(const std::vector<int> &in_vector,
                              uint32_t size_per_prop, uint32_t wp_count) {
  if (in_vector.empty() || wp_count == 0) {
    return in_vector;
  }

  std::vector<int> out_buffer(in_vector.size());
  uint32_t write_i = 0;
  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      out_buffer[write_i] = in_vector[j];
      write_i++;
    }
  }
  return out_buffer;
}

void WorkDispatcher::unshuffleVector(const std::vector<int> &in_buffer,
                                     uint32_t size_per_prop, uint32_t wp_count,
                                     std::vector<int> &out_vector) {
  if (in_buffer.empty() || wp_count == 0) {
    out_vector = in_buffer;
    return;
  }

  out_vector.resize(in_buffer.size());
  uint32_t read_i = 0;
  for (uint32_t i = 0; i < wp_count; i++) {
    for (uint32_t j = i; j < size_per_prop; j += wp_count) {
      out_vector[j] = in_buffer[read_i];
      read_i++;
    }
  }
}

std::vector<double>
WorkDispatcher::packBuffer(const double *cell_data, uint32_t cell_count,
                           uint32_t prop_count,
                           const WorkPackageMetadata &meta) {
  const uint32_t data_len = cell_count * prop_count;
  std::vector<double> buffer(data_len + BUFFER_OFFSET);

  if (cell_data != nullptr && data_len > 0) {
    std::copy(cell_data, cell_data + data_len, buffer.begin());
  }

  buffer[data_len] = static_cast<double>(meta.wp_size);
  buffer[data_len + 1] = static_cast<double>(meta.iteration);
  buffer[data_len + 2] = meta.dt;
  buffer[data_len + 3] = meta.sim_time;
  buffer[data_len + 4] = static_cast<double>(meta.start_index);

  return buffer;
}

bool WorkDispatcher::unpackBuffer(const std::vector<double> &buffer,
                                  uint32_t prop_count,
                                  std::vector<std::vector<double>> &out_cells,
                                  WorkPackageMetadata &out_meta) {
  if (buffer.size() < BUFFER_OFFSET || prop_count == 0) {
    return false;
  }

  const uint32_t data_len = buffer.size() - BUFFER_OFFSET;
  const uint32_t cell_count = data_len / prop_count;

  if (data_len % prop_count != 0) {
    return false;
  }

  out_meta.wp_size = static_cast<uint32_t>(buffer[data_len]);
  out_meta.iteration = static_cast<uint32_t>(buffer[data_len + 1]);
  out_meta.dt = buffer[data_len + 2];
  out_meta.sim_time = buffer[data_len + 3];
  out_meta.start_index = static_cast<uint32_t>(buffer[data_len + 4]);

  out_cells.resize(cell_count);
  for (uint32_t i = 0; i < cell_count; ++i) {
    out_cells[i].assign(buffer.begin() + i * prop_count,
                        buffer.begin() + (i + 1) * prop_count);
  }

  return true;
}

DispatchTimings WorkDispatcher::dispatch(Field &chem_field, double dt,
                                         uint32_t iteration, double sim_time,
                                         bool print_progress) {
  DispatchTimings timings;
  int comm_size = 1;
  MPI_Comm_size(comm_, &comm_size);

  const uint32_t n_cells = chem_field.GetRequestedVecSize();
  const uint32_t prop_count = chem_field.GetProps().size();
  const auto wp_sizes = calculatePackageSizes(n_cells, default_wp_size_);

  if (comm_size <= 1 || wp_sizes.empty()) {
    return timings;
  }

  double seq_a = MPI_Wtime();
  std::vector<double> mpi_buffer =
      shuffleField(chem_field.AsVector(), n_cells, prop_count, wp_sizes.size());
  double seq_b = MPI_Wtime();
  timings.sequential_time += seq_b - seq_a;

  int pkg_to_send = static_cast<int>(wp_sizes.size());
  int pkg_to_recv = static_cast<int>(wp_sizes.size());
  int free_workers = comm_size - 1;
  int count_pkgs = 0;

  const double *work_pointer = mpi_buffer.data();
  std::vector<WorkerInfo> worker_list(comm_size - 1);

  double loop_start = MPI_Wtime();

  while (pkg_to_recv > 0) {
    if (print_progress) {
      printProgressbar(count_pkgs, static_cast<int>(wp_sizes.size()));
    }
    if (pkg_to_send > 0) {
      sendPkgs(comm_, comm_size, worker_list, work_pointer, pkg_to_send,
               count_pkgs, free_workers, dt, iteration, sim_time, prop_count,
               wp_sizes);
    }
    recvPkgs(comm_, worker_list, pkg_to_recv, pkg_to_send > 0, free_workers,
             timings.idle_time);
  }

  if (print_progress) {
    std::cout << std::endl;
  }

  // Advise workers to end chemistry iteration
  for (int i = 1; i < comm_size; ++i) {
    MPI_Send(nullptr, 0, MPI_DOUBLE, i, LOOP_END, comm_);
  }

  double loop_end = MPI_Wtime();
  timings.send_recv_time += loop_end - loop_start;

  double seq_c = MPI_Wtime();
  std::vector<double> out_vec(mpi_buffer.size());
  unshuffleField(mpi_buffer, n_cells, prop_count, wp_sizes.size(), out_vec);
  chem_field = out_vec;
  double seq_d = MPI_Wtime();
  timings.sequential_time += seq_d - seq_c;

  return timings;
}

} // namespace poet
