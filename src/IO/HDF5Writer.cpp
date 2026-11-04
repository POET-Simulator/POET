#include "HDF5Writer.hpp"

#include <filesystem>
#include <highfive/highfive.hpp>
#include <set>
#include <stdexcept>

namespace poet {

HDF5Writer::HDF5Writer(const std::string &filePath, uint32_t rows, uint32_t cols)
    : filePath_(filePath), rows_(rows), cols_(cols),
      dataSpace_({static_cast<size_t>(rows_), static_cast<size_t>(cols_)}) {
  std::filesystem::path p(filePath);
  if (p.has_parent_path()) {
    std::filesystem::create_directories(p.parent_path());
  }

  file_ = std::make_unique<HighFive::File>(filePath, HighFive::File::Overwrite);

  props_.add(HighFive::Chunking(
      {static_cast<size_t>(rows_), static_cast<size_t>(cols_)}));
  props_.add(HighFive::Shuffle());
  props_.add(HighFive::Deflate(3));
}

void HDF5Writer::addIteration(uint32_t iteration, double simTime,
                              const Field &field) {
  writtenIterations_.push_back(iteration);
  writtenSimTimes_.push_back(simTime);

  std::string groupName = "iteration_" + std::to_string(iteration);
  auto group = file_->createGroup(groupName);

  group.createAttribute("Time", simTime);
  group.createAttribute("sim_time", simTime);
  group.createAttribute("Iteration", iteration);

  for (const auto &prop : field.GetProps()) {
    const auto &colData = field[prop];
    if (colData.size() == rows_ * cols_) {
      auto dataset = group.createDataSet<double>(prop, dataSpace_, props_);
      dataset.write_raw(colData.data());
    }
  }
}

void HDF5Writer::addIteration(uint32_t iteration, double simTime,
                              const Field &transField, const Field &chemField) {
  writtenIterations_.push_back(iteration);
  writtenSimTimes_.push_back(simTime);

  std::string groupName = "iteration_" + std::to_string(iteration);
  auto group = file_->createGroup(groupName);

  group.createAttribute("Time", simTime);
  group.createAttribute("sim_time", simTime);
  group.createAttribute("Iteration", iteration);

  std::set<std::string> written_props;

  // Write transport field first
  for (const auto &prop : transField.GetProps()) {
    const auto &colData = transField[prop];
    if (colData.size() == rows_ * cols_) {
      auto dataset = group.createDataSet<double>(prop, dataSpace_, props_);
      dataset.write_raw(colData.data());
      written_props.insert(prop);
    }
  }

  // Write chemical field
  for (const auto &prop : chemField.GetProps()) {
    if (written_props.find(prop) != written_props.end()) {
      continue;
    }
    const auto &colData = chemField[prop];
    if (colData.size() == rows_ * cols_) {
      auto dataset = group.createDataSet<double>(prop, dataSpace_, props_);
      dataset.write_raw(colData.data());
      written_props.insert(prop);
    }
  }
}

void HDF5Writer::writeTimings(double totalSimTime, double chemTime,
                              double diffTime,
                              const std::vector<double> &workerIdle,
                              const std::vector<double> &workerPhreeqc) {
  auto timingsGroup = file_->createGroup("Timings");
  timingsGroup.createDataSet("TotalSimTime", totalSimTime);
  timingsGroup.createDataSet("ChemistryTime", chemTime);
  timingsGroup.createDataSet("DiffusionTime", diffTime);

  if (!workerIdle.empty()) {
    timingsGroup.createDataSet("WorkerIdle", workerIdle);
  }
  if (!workerPhreeqc.empty()) {
    timingsGroup.createDataSet("WorkerPhreeqc", workerPhreeqc);
  }

  if (!writtenIterations_.empty()) {
    timingsGroup.createDataSet("Iterations", writtenIterations_);
    timingsGroup.createDataSet("SimTimes", writtenSimTimes_);
  }
}

} // namespace poet
