#ifndef POET_IO_IOUTPUT_SINK_HPP_
#define POET_IO_IOUTPUT_SINK_HPP_

#include "Core/SimulationState.hpp"

#include <cstdint>
#include <map>
#include <string>

namespace poet {

/**
 * @brief Abstract interface for simulation result and metrics output.
 *
 * Implemented by RInsideOutputSink (calling R SaveRObj) or native sinks (HDF5, CSV).
 */
class IOutputSink {
public:
  virtual ~IOutputSink() = default;

  /**
   * @brief Write snapshot of the simulation state after an iteration.
   *
   * @param iteration 1-based iteration counter
   * @param state Active simulation state containing transport & chemistry fields
   */
  virtual void writeIteration(uint32_t iteration, const SimulationState &state) = 0;

  /**
   * @brief Write performance and profiling timings at simulation conclusion.
   *
   * @param name Dataset name / identifier (e.g. "timings")
   * @param timings Map of category/metric name to duration in seconds
   */
  virtual void writeProfiling(const std::string &name,
                              const std::map<std::string, double> &timings) = 0;
};

/**
 * @brief No-op output sink for headless execution or benchmarking.
 */
class NullOutputSink : public IOutputSink {
public:
  void writeIteration(uint32_t /*iteration*/, const SimulationState &/*state*/) override {}
  void writeProfiling(const std::string &/*name*/,
                      const std::map<std::string, double> &/*timings*/) override {}
};

} // namespace poet

#endif // POET_IO_IOUTPUT_SINK_HPP_
