#include "HDF5Writer.hpp"
#include "Filters/HDF5FilterBlosc.hpp"
#include "Filters/HDF5FilterZstd.hpp"
#include "Filters/HDF5Filters.hpp"

#include <filesystem>
#include <numeric>
#include <set>
#include <stdexcept>

namespace poet {

HDF5Writer::HDF5Writer(const std::string &filePath, uint32_t rows, uint32_t cols,
                       CompressionType compression, uint32_t compression_level)
    : filePath_(filePath), spatial_dims_({static_cast<size_t>(rows), static_cast<size_t>(cols)}),
      compression_type_(compression), compression_level_(compression_level) {
  totalCells_ = static_cast<size_t>(rows) * static_cast<size_t>(cols);
  initFile(filePath);
}

HDF5Writer::HDF5Writer(const std::string &filePath, const std::vector<uint32_t> &dims,
                       CompressionType compression, uint32_t compression_level)
    : filePath_(filePath), compression_type_(compression), compression_level_(compression_level) {
  if (dims.empty()) {
    throw std::runtime_error("HDF5Writer: spatial dimensions cannot be empty");
  }
  spatial_dims_.reserve(dims.size());
  totalCells_ = 1;
  for (uint32_t d : dims) {
    spatial_dims_.push_back(static_cast<size_t>(d));
    totalCells_ *= static_cast<size_t>(d);
  }
  initFile(filePath);
}

HDF5Writer::HDF5Writer(const std::string &filePath, uint32_t cells,
                       CompressionType compression, uint32_t compression_level)
    : filePath_(filePath), spatial_dims_({static_cast<size_t>(cells)}),
      totalCells_(static_cast<size_t>(cells)),
      compression_type_(compression), compression_level_(compression_level) {
  initFile(filePath);
}

void HDF5Writer::initFile(const std::string &filePath) {
  registerHDF5CompressionFilters();

  std::filesystem::path p(filePath);
  if (p.has_parent_path()) {
    std::filesystem::create_directories(p.parent_path());
  }

  file_ = std::make_unique<HighFive::File>(filePath, HighFive::File::Overwrite);

  speciesGroup_ = file_->createGroup("Species");
  metaGroup_ = file_->createGroup("Meta");

  HighFive::DataSetCreateProps metaProps;
  metaProps.add(HighFive::Chunking({64}));

  metaIterations_ = metaGroup_.createDataSet<uint32_t>(
      "Iterations",
      HighFive::DataSpace({0}, {HighFive::DataSpace::UNLIMITED}), metaProps);

  metaTimesteps_ = metaGroup_.createDataSet<double>(
      "Timesteps",
      HighFive::DataSpace({0}, {HighFive::DataSpace::UNLIMITED}), metaProps);
}

void HDF5Writer::writeSpeciesSlice(const std::string &prop,
                                   const std::vector<double> &colData,
                                   size_t step_idx) {
  if (!speciesGroup_.exist(prop)) {
    std::vector<size_t> init_dims = {0};
    init_dims.insert(init_dims.end(), spatial_dims_.begin(), spatial_dims_.end());

    std::vector<size_t> max_dims = {HighFive::DataSpace::UNLIMITED};
    max_dims.insert(max_dims.end(), spatial_dims_.begin(), spatial_dims_.end());

    std::vector<size_t> chunk_dims = {1};
    chunk_dims.insert(chunk_dims.end(), spatial_dims_.begin(), spatial_dims_.end());

    HighFive::DataSetCreateProps props;
    props.add(HighFive::Chunking(chunk_dims));

    switch (compression_type_) {
    case CompressionType::DEFLATE:
      props.add(HighFive::Shuffle());
      props.add(HighFive::Deflate(compression_level_));
      break;
    case CompressionType::ZSTD:
#ifdef POET_HAVE_ZSTD
      props.add(HighFive::Shuffle());
      props.add(HDF5Zstd{compression_level_});
#else
      throw std::runtime_error("POET was compiled without Zstandard support");
#endif
      break;
    case CompressionType::BLOSC:
#ifdef POET_HAVE_BLOSC
      props.add(HDF5Blosc{compression_level_});
#else
      throw std::runtime_error("POET was compiled without Blosc support");
#endif
      break;
    case CompressionType::NONE:
      break;
    }

    speciesGroup_.createDataSet<double>(
        prop, HighFive::DataSpace(init_dims, max_dims), props);
  }

  auto dataset = speciesGroup_.getDataSet(prop);

  std::vector<size_t> new_dims = {step_idx + 1};
  new_dims.insert(new_dims.end(), spatial_dims_.begin(), spatial_dims_.end());
  dataset.resize(new_dims);

  std::vector<size_t> offset = {step_idx};
  offset.insert(offset.end(), spatial_dims_.size(), 0);

  std::vector<size_t> count = {1};
  count.insert(count.end(), spatial_dims_.begin(), spatial_dims_.end());

  dataset.select(offset, count).write_raw(colData.data());
}

void HDF5Writer::addIteration(uint32_t iteration, double simTime,
                              const Field &field) {
  size_t step_idx = writtenIterations_.size();

  for (const auto &prop : field.GetProps()) {
    const auto &colData = field[prop];
    if (colData.size() == totalCells_) {
      writeSpeciesSlice(prop, colData, step_idx);
    }
  }

  // Update /Meta/Iterations and /Meta/Timesteps
  metaIterations_.resize({step_idx + 1});
  metaIterations_.select({step_idx}, {1}).write(std::vector<uint32_t>{iteration});

  metaTimesteps_.resize({step_idx + 1});
  metaTimesteps_.select({step_idx}, {1}).write(std::vector<double>{simTime});

  writtenIterations_.push_back(iteration);
  writtenSimTimes_.push_back(simTime);
}

void HDF5Writer::addIteration(uint32_t iteration, double simTime,
                              const Field &transField, const Field &chemField) {
  size_t step_idx = writtenIterations_.size();
  std::set<std::string> written_props;

  // Write transport field first
  for (const auto &prop : transField.GetProps()) {
    const auto &colData = transField[prop];
    if (colData.size() == totalCells_) {
      writeSpeciesSlice(prop, colData, step_idx);
      written_props.insert(prop);
    }
  }

  // Write chemistry field
  for (const auto &prop : chemField.GetProps()) {
    if (written_props.find(prop) != written_props.end()) {
      continue;
    }
    const auto &colData = chemField[prop];
    if (colData.size() == totalCells_) {
      writeSpeciesSlice(prop, colData, step_idx);
      written_props.insert(prop);
    }
  }

  // Update /Meta/Iterations and /Meta/Timesteps
  metaIterations_.resize({step_idx + 1});
  metaIterations_.select({step_idx}, {1}).write(std::vector<uint32_t>{iteration});

  metaTimesteps_.resize({step_idx + 1});
  metaTimesteps_.select({step_idx}, {1}).write(std::vector<double>{simTime});

  writtenIterations_.push_back(iteration);
  writtenSimTimes_.push_back(simTime);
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
