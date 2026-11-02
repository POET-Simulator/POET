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

private:
  std::string filePath_;
  uint32_t rows_;
  uint32_t cols_;
  std::unique_ptr<HighFive::File> file_;
  HighFive::DataSetCreateProps props_;
  HighFive::DataSpace dataSpace_;
};

} // namespace poet
