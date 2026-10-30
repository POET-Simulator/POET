#ifndef POET_CHEMISTRY_WORK_DISPATCHER_HPP_
#define POET_CHEMISTRY_WORK_DISPATCHER_HPP_

/**
 * @file WorkDispatcher.hpp
 * @brief Dynamic work package partitioning, interleaving, and MPI scheduling.
 * @author POET Development Team
 * @date 2026
 */

#include "ChemistryDefs.hpp"
#include "DataStructures/Field.hpp"

#include <cstdint>
#include <mpi.h>
#include <vector>

namespace poet {

/**
 * @struct DispatchTimings
 * @brief Performance timings recorded during an MPI dispatch cycle.
 */
struct DispatchTimings {
  double idle_time{0.0};       //!< Master idle wait time during MPI_Probe (seconds)
  double sequential_time{0.0}; //!< Time spent in field shuffling and unshuffling (seconds)
  double send_recv_time{0.0};  //!< Wall-clock duration of the active send/receive loop (seconds)
};

/**
 * @struct WorkPackageMetadata
 * @brief Header metadata appended to MPI work package buffers.
 */
struct WorkPackageMetadata {
  uint32_t wp_size{0};     //!< Number of cells contained in the package
  uint32_t iteration{0};   //!< Current simulation iteration index
  double dt{0.0};          //!< Timestep size for the chemical calculation (seconds)
  double sim_time{0.0};    //!< Accumulated physical simulation time (seconds)
  uint32_t start_index{0}; //!< Global domain index of the first cell in package
};

/**
 * @class WorkDispatcher
 * @brief Master-side work packetizer and dynamic MPI dispatcher.
 *
 * Handles grid cell partitioning, spatial interleaving (shuffling/unshuffling)
 * to disperse localized reaction fronts across workers and prevent DHT hotspots,
 * transfer buffer serialization, and asynchronous master-worker scheduling.
 */
class WorkDispatcher {
public:
  static constexpr uint32_t BUFFER_OFFSET = 5; //!< Count of double values reserved for header metadata

  /**
   * @brief Construct a new WorkDispatcher instance.
   *
   * @param default_wp_size Default number of grid cells per work package.
   * @param comm MPI communicator (typically MPI_COMM_WORLD).
   */
  explicit WorkDispatcher(uint32_t default_wp_size = 100,
                          MPI_Comm comm = MPI_COMM_WORLD);

  /**
   * @brief Calculate package sizes for partitioning total grid cells.
   *
   * @param total_cells Total number of cells to partition across packages.
   * @param target_wp_size Target work package size.
   * @param balance If true, evenly balances cell counts across packages
   * (default); if false, uses fixed target_wp_size with remainder at the end.
   * @return std::vector<uint32_t> Sizes of individual packages.
   */
  static std::vector<uint32_t> calculatePackageSizes(uint32_t total_cells,
                                                     uint32_t target_wp_size,
                                                     bool balance = true);

  /**
   * @brief Shuffles a field buffer from column-major order to package-interleaved order.
   *
   * @param in_field Raw column-major input field values.
   * @param size_per_prop Total number of cells per chemical property.
   * @param prop_count Number of chemical components/properties.
   * @param wp_count Total number of work packages.
   * @return std::vector<double> Interleaved transfer buffer.
   */
  static std::vector<double> shuffleField(const std::vector<double> &in_field,
                                          uint32_t size_per_prop,
                                          uint32_t prop_count,
                                          uint32_t wp_count);

  /**
   * @brief Unshuffles package-interleaved buffer back into original column-major order.
   *
   * @param in_buffer Interleaved buffer received from workers.
   * @param size_per_prop Total number of cells per property.
   * @param prop_count Number of chemical components/properties.
   * @param wp_count Total number of work packages.
   * @param[out] out_field Reassembled column-major field vector.
   */
  static void unshuffleField(const std::vector<double> &in_buffer,
                             uint32_t size_per_prop, uint32_t prop_count,
                             uint32_t wp_count, std::vector<double> &out_field);

  /**
   * @brief Shuffles an integer vector (e.g., validity flags) across packages.
   *
   * @param in_vector Input integer vector of length size_per_prop.
   * @param size_per_prop Total number of cells.
   * @param wp_count Total number of work packages.
   * @return std::vector<int> Interleaved integer vector.
   */
  static std::vector<int> shuffleVector(const std::vector<int> &in_vector,
                                        uint32_t size_per_prop,
                                        uint32_t wp_count);

  /**
   * @brief Unshuffles an integer vector back into original cell ordering.
   *
   * @param in_buffer Interleaved integer buffer.
   * @param size_per_prop Total number of cells.
   * @param wp_count Total number of work packages.
   * @param[out] out_vector Reordered output integer vector.
   */
  static void unshuffleVector(const std::vector<int> &in_buffer,
                              uint32_t size_per_prop, uint32_t wp_count,
                              std::vector<int> &out_vector);

  /**
   * @brief Pack a work package into an MPI transfer buffer (cell data + metadata header).
   *
   * @param cell_data Pointer to contiguous raw cell values.
   * @param cell_count Number of cells in this package.
   * @param prop_count Number of chemical properties per cell.
   * @param meta WorkPackageMetadata structure to append as buffer header.
   * @return std::vector<double> Serialized buffer ready for MPI transmission.
   */
  static std::vector<double> packBuffer(const double *cell_data,
                                        uint32_t cell_count,
                                        uint32_t prop_count,
                                        const WorkPackageMetadata &meta);

  /**
   * @brief Unpack an MPI transfer buffer into individual cell vectors and metadata.
   *
   * @param buffer Contiguous buffer received from MPI.
   * @param prop_count Number of chemical properties per cell.
   * @param[out] out_cells Deserialized vector of cell vectors.
   * @param[out] out_meta Extracted metadata header.
   * @return bool True if unpacking succeeded, false on size mismatch or corruption.
   */
  static bool unpackBuffer(const std::vector<double> &buffer,
                           uint32_t prop_count,
                           std::vector<std::vector<double>> &out_cells,
                           WorkPackageMetadata &out_meta);

  /**
   * @brief Dispatches chemical field cells across available MPI workers.
   *
   * Partitions, shuffles, sends packages to free workers, probes and receives
   * completed packages non-blockingly, and unshuffles results back into chem_field.
   *
   * @param chem_field In/Out chemical field to be simulated.
   * @param dt Current time step size (seconds).
   * @param iteration Current 1-based coupling iteration index.
   * @param sim_time Current accumulated simulation time (seconds).
   * @param print_progress Whether to output an ASCII progress bar to stdout.
   * @return DispatchTimings Accumulated idle, sequential, and send/recv timings.
   */
  DispatchTimings dispatch(Field &chem_field, double dt, uint32_t iteration,
                           double sim_time, bool print_progress = false);

  /**
   * @brief Get the configured default work package size.
   * @return uint32_t Default cell count per work package.
   */
  uint32_t getDefaultWorkPackageSize() const { return default_wp_size_; }

  /**
   * @brief Set the default work package size.
   * @param wp_size Target cell count per work package.
   */
  void setDefaultWorkPackageSize(uint32_t wp_size) {
    default_wp_size_ = wp_size;
  }

  /**
   * @brief Get the MPI communicator used for scheduling.
   * @return MPI_Comm The MPI communicator.
   */
  MPI_Comm getCommunicator() const { return comm_; }

private:
  uint32_t default_wp_size_;
  MPI_Comm comm_;
};

} // namespace poet

#endif // POET_CHEMISTRY_WORK_DISPATCHER_HPP_
