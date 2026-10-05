#pragma once

#include <cstdint>
#include <vector>

namespace poet {

enum DHT_PROP_TYPES { DHT_TYPE_DEFAULT, DHT_TYPE_CHARGE, DHT_TYPE_TOTAL };
enum CHEMISTRY_OUT_SOURCE { CHEM_PQC, CHEM_DHT, CHEM_INTERP, CHEM_AISURR };

enum ChemFunctionType {
  CHEM_FIELD_INIT = 0,
  CHEM_DHT_ENABLE,
  CHEM_DHT_SIGNIF_VEC,
  CHEM_DHT_SNAPS,
  CHEM_DHT_READ_FILE,
  CHEM_IP_ENABLE,
  CHEM_IP_MIN_ENTRIES,
  CHEM_IP_SIGNIF_VEC,
  CHEM_WORK_LOOP,
  CHEM_PERF,
  CHEM_BREAK_MAIN_LOOP,
  CHEM_AI_BCAST_VALIDITY
};

enum ChemLoopTag { LOOP_WORK = 0, LOOP_END = 1 };

enum ChemPerfType {
  WORKER_PHREEQC = 0,
  WORKER_DHT_GET,
  WORKER_DHT_FILL,
  WORKER_IDLE,
  WORKER_IP_WRITE,
  WORKER_IP_READ,
  WORKER_IP_GATHER,
  WORKER_IP_FCALL,
  WORKER_IP_CALLS,
  WORKER_DHT_HITS,
  WORKER_DHT_EVICTIONS,
  WORKER_PHT_HITS
};

struct WorkPackage {
  std::size_t size;
  std::vector<std::vector<double>> input;
  std::vector<std::vector<double>> output;
  std::vector<std::uint8_t> mapping;

  WorkPackage(std::size_t _size)
      : size(_size), input(size), output(size), mapping(size, CHEM_PQC) {}
};

} // namespace poet