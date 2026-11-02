#ifndef POET_CHEMISTRY_DEFS_HPP_
#define POET_CHEMISTRY_DEFS_HPP_

/**
 * @file ChemistryDefs.hpp
 * @brief Common enums, constants, and data structures for the POET chemistry module.
 * @author POET Development Team
 * @date 2026
 */

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace poet {

/**
 * @enum DHT_PROP_TYPES
 * @brief Types of chemical properties stored in the Distributed Hash Table.
 */
enum DHT_PROP_TYPES {
  DHT_TYPE_DEFAULT, //!< Standard chemical component concentration
  DHT_TYPE_CHARGE,  //!< Net solution charge
  DHT_TYPE_TOTAL    //!< Total elemental mass balance
};

/**
 * @enum CHEMISTRY_OUT_SOURCE
 * @brief Origin of calculated cell chemical composition.
 */
enum CHEMISTRY_OUT_SOURCE {
  CHEM_PQC,    //!< Evaluated directly by Phreeqc
  CHEM_DHT,    //!< Retrieved from Distributed Hash Table (exact match)
  CHEM_INTERP, //!< Evaluated via Proximity Hash Table interpolation
  CHEM_AISURR  //!< Predicted by AI surrogate model
};

/**
 * @enum DHTSnapType
 * @brief Snapshot dumping frequency for the Distributed Hash Table.
 */
enum DHTSnapType {
  DHT_SNAPS_DISABLED = 0, //!< Snapshot writing disabled
  DHT_SNAPS_SIMEND = 1,   //!< Write snapshot only after simulation completion
  DHT_SNAPS_ITEREND = 2   //!< Write snapshot after every coupling iteration
};

/**
 * @struct SurrogateSetup
 * @brief Parameters for configuring surrogate models (DHT, PHT, AI surrogate).
 */
struct SurrogateSetup {
  std::vector<std::string> prop_names;         //!< Names of transported chemical species
  std::array<double, 2> base_totals{0.0, 0.0}; //!< Baseline minimum H and O concentrations
  bool has_het_ids{false};                     //!< True if domain contains heterogeneous material IDs

  bool dht_enabled{false};                     //!< True if Distributed Hash Table caching is enabled
  std::uint32_t dht_size_mb{0};                //!< Maximum memory allocated for DHT in Megabytes
  int dht_snaps{DHT_SNAPS_DISABLED};           //!< Snapshot export frequency (DHTSnapType)
  std::string dht_out_dir;                     //!< Directory path for saving DHT snapshot files

  bool interp_enabled{false};                  //!< True if local linear interpolation is enabled
  std::uint32_t interp_bucket_size{0};         //!< Maximum entries per hash bucket in PHT
  std::uint32_t interp_size_mb{0};             //!< Maximum memory allocated for PHT in Megabytes
  std::uint32_t interp_min_entries{0};         //!< Minimum data points required to perform interpolation
  bool ai_surrogate_enabled{false};            //!< True if online neural/ML surrogate is active
};

/**
 * @enum ChemFunctionType
 * @brief Broadcast command tags transmitted from master to worker ranks.
 */
enum ChemFunctionType {
  CHEM_FIELD_INIT = 0,    //!< Notify workers of grid dimensions and property counts
  CHEM_DHT_ENABLE,        //!< Configure DHT parameters on workers
  CHEM_DHT_SIGNIF_VEC,    //!< Transmit significance key vector for DHT hashing
  CHEM_DHT_SNAPS,         //!< Configure snapshot dump schedule
  CHEM_DHT_READ_FILE,     //!< Instruct workers to pre-fill DHT from dump file
  CHEM_IP_ENABLE,         //!< Configure PHT interpolation table on workers
  CHEM_IP_MIN_ENTRIES,    //!< Set minimum required entries for interpolation
  CHEM_IP_SIGNIF_VEC,     //!< Transmit significance vector for interpolation
  CHEM_WORK_LOOP,         //!< Command workers to enter active work package receive loop
  CHEM_PERF,              //!< Query compute timings and cache hit metrics from workers
  CHEM_BREAK_MAIN_LOOP,   //!< Advise workers to terminate event loops and finalize
  CHEM_AI_BCAST_VALIDITY  //!< Broadcast AI surrogate validity mask to workers
};

/**
 * @enum ChemLoopTag
 * @brief MPI message tags identifying work packages and loop termination.
 */
enum ChemLoopTag {
  LOOP_WORK = 0, //!< Active work package buffer message
  LOOP_END = 1   //!< End of current iteration dispatch loop
};

/**
 * @enum ChemPerfType
 * @brief Metric identifiers queried by the master during performance aggregation.
 */
enum ChemPerfType {
  WORKER_PHREEQC = 0,    //!< Accumulated Phreeqc execution runtime
  WORKER_DHT_GET,        //!< Accumulated DHT query runtime
  WORKER_DHT_FILL,       //!< Accumulated DHT write runtime
  WORKER_IDLE,           //!< Accumulated worker idle wait time
  WORKER_IP_WRITE,       //!< Accumulated PHT table write time
  WORKER_IP_READ,        //!< Accumulated PHT table read time
  WORKER_IP_GATHER,      //!< Accumulated DHT gather time for interpolation
  WORKER_IP_FCALL,       //!< Accumulated interpolation calculation runtime
  WORKER_IP_CALLS,       //!< Total number of successful interpolation calls
  WORKER_DHT_HITS,       //!< Total count of DHT cache hits
  WORKER_DHT_EVICTIONS,  //!< Total count of DHT bucket evictions
  WORKER_PHT_HITS        //!< Total count of PHT cache hits
};

/**
 * @struct WorkPackage
 * @brief In-memory representation of a localized chunk of grid cells during simulation.
 */
struct WorkPackage {
  std::size_t size;                               //!< Number of cells in this package
  std::vector<std::vector<double>> input;         //!< Input chemical species concentrations
  std::vector<std::vector<double>> output;        //!< Resulting chemical concentrations after reaction
  std::vector<std::uint8_t> mapping;              //!< Execution origin tag (CHEM_PQC, CHEM_DHT, etc.)

  /**
   * @brief Construct a new WorkPackage of given cell capacity.
   * @param _size Count of cells.
   */
  explicit WorkPackage(std::size_t _size)
      : size(_size), input(size), output(size), mapping(size, CHEM_PQC) {}
};

} // namespace poet

#endif // POET_CHEMISTRY_DEFS_HPP_
