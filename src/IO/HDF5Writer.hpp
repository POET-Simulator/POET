#pragma once

#include "DataStructures/Field.hpp"
#include <highfive/highfive.hpp>
#include <memory>
#include <poet.hpp>
#include <string>
#include <vector>

namespace poet {

class HDF5Writer {
public:
  HDF5Writer(const std::string &filePath, uint32_t rows, uint32_t cols,
             CompressionType compression = CompressionType::DEFLATE,
             uint32_t compression_level = 3);
  HDF5Writer(const std::string &filePath, const std::vector<uint32_t> &dims,
             CompressionType compression = CompressionType::DEFLATE,
             uint32_t compression_level = 3);
  explicit HDF5Writer(const std::string &filePath, uint32_t cells,
                      CompressionType compression = CompressionType::DEFLATE,
                      uint32_t compression_level = 3);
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
  const std::vector<size_t> &getSpatialDims() const {
    return spatial_dims_;
  }

private:
  void initFile(const std::string &filePath);
  void writeSpeciesSlice(const std::string &prop, const std::vector<double> &colData,
                         size_t step_idx);

  std::string filePath_;
  std::vector<size_t> spatial_dims_;
  size_t totalCells_{0};
  CompressionType compression_type_{CompressionType::DEFLATE};
  uint32_t compression_level_{3};

  std::unique_ptr<HighFive::File> file_;
  HighFive::Group speciesGroup_;
  HighFive::Group metaGroup_;
  HighFive::DataSet metaIterations_;
  HighFive::DataSet metaTimesteps_;

  std::vector<uint32_t> writtenIterations_;
  std::vector<double> writtenSimTimes_;
};

} // namespace poet
