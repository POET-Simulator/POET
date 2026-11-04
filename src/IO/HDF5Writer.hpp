#pragma once

#include "DataStructures/Field.hpp"
#include <highfive/highfive.hpp>
#include <memory>
#include <string>
#include <vector>

namespace poet {

class HDF5Writer {
public:
  HDF5Writer(const std::string &filePath, uint32_t rows, uint32_t cols);
  ~HDF5Writer() = default;

  void addIteration(uint32_t iteration, double simTime, const Field &field);
  void addIteration(uint32_t iteration, double simTime, const Field &transField,
                    const Field &chemField);

  void writeTimings(double totalSimTime, double chemTime, double diffTime,
                    const std::vector<double> &workerIdle = {},
                    const std::vector<double> &workerPhreeqc = {});

  const std::vector<uint32_t> &getWrittenIterations() const {
    return writtenIterations_;
  }
  const std::vector<double> &getWrittenSimTimes() const {
    return writtenSimTimes_;
  }

private:
  std::string filePath_;
  uint32_t rows_;
  uint32_t cols_;
  std::unique_ptr<HighFive::File> file_;
  HighFive::DataSetCreateProps props_;
  HighFive::DataSpace dataSpace_;
  std::vector<uint32_t> writtenIterations_;
  std::vector<double> writtenSimTimes_;
};

} // namespace poet
