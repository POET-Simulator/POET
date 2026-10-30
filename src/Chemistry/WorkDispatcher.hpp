#ifndef POET_CHEMISTRY_WORK_DISPATCHER_HPP_
#define POET_CHEMISTRY_WORK_DISPATCHER_HPP_

#include "ChemistryDefs.hpp"
#include "DataStructures/Field.hpp"

#include <cstdint>
#include <mpi.h>
#include <vector>

namespace poet {

/**
 * @brief Metadata appended to MPI work package buffers.
 */
struct WorkPackageMetadata {
  uint32_t wp_size{0};
  uint32_t iteration{0};
  double dt{0.0};
  double sim_time{0.0};
  uint32_t start_index{0};
};

/**
 * @brief Master-side work packetizer and MPI dispatcher.
 *
 * Handles grid cell partitioning, spatial shuffling/unshuffling to prevent
 * worker hotspots, buffer serialization and MPI master-worker distribution.
 */
class WorkDispatcher {
public:
  static constexpr uint32_t BUFFER_OFFSET = 5;

  /**
   * @brief Construct a new WorkDispatcher
   *
   * @param default_wp_size Default number of cells per work package
   * @param comm MPI communicator (typically MPI_COMM_WORLD)
   */
  explicit WorkDispatcher(uint32_t default_wp_size = 100,
                          MPI_Comm comm = MPI_COMM_WORLD);

  /**
   * @brief Calculate package sizes for partitioning total cells.
   *
   * @param total_cells Total number of cells to partition
   * @param target_wp_size Target work package size
   * @param balance If true, evenly balances cell counts across packages
   * (default); if false, uses fixed target_wp_size with remainder at the end.
   * @return std::vector<uint32_t> Sizes of individual packages
   */
  static std::vector<uint32_t> calculatePackageSizes(uint32_t total_cells,
                                                     uint32_t target_wp_size,
                                                     bool balance = true);

  /**
   * @brief Shuffles a field buffer from column-major order to
   * package-interleaved order.
   */
  static std::vector<double> shuffleField(const std::vector<double> &in_field,
                                          uint32_t size_per_prop,
                                          uint32_t prop_count,
                                          uint32_t wp_count);

  /**
   * @brief Unshuffles package-interleaved buffer back into original
   * column-major order.
   */
  static void unshuffleField(const std::vector<double> &in_buffer,
                             uint32_t size_per_prop, uint32_t prop_count,
                             uint32_t wp_count, std::vector<double> &out_field);

  /**
   * @brief Shuffles an integer vector (e.g., validity flags) across packages.
   */
  static std::vector<int> shuffleVector(const std::vector<int> &in_vector,
                                        uint32_t size_per_prop,
                                        uint32_t wp_count);

  /**
   * @brief Unshuffles an integer vector back into original cell ordering.
   */
  static void unshuffleVector(const std::vector<int> &in_buffer,
                              uint32_t size_per_prop, uint32_t wp_count,
                              std::vector<int> &out_vector);

  /**
   * @brief Pack a work package into an MPI transfer buffer (cells + metadata).
   */
  static std::vector<double> packBuffer(const double *cell_data,
                                        uint32_t cell_count,
                                        uint32_t prop_count,
                                        const WorkPackageMetadata &meta);

  /**
   * @brief Unpack an MPI transfer buffer into individual cell vectors and
   * metadata.
   */
  static bool unpackBuffer(const std::vector<double> &buffer,
                           uint32_t prop_count,
                           std::vector<std::vector<double>> &out_cells,
                           WorkPackageMetadata &out_meta);

  uint32_t getDefaultWorkPackageSize() const { return default_wp_size_; }
  void setDefaultWorkPackageSize(uint32_t wp_size) {
    default_wp_size_ = wp_size;
  }

  MPI_Comm getCommunicator() const { return comm_; }

private:
  uint32_t default_wp_size_;
  MPI_Comm comm_;
};

} // namespace poet

#endif // POET_CHEMISTRY_WORK_DISPATCHER_HPP_
