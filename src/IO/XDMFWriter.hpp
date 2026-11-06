#pragma once

#include "DataStructures/Field.hpp"
#include <string>
#include <tinyxml2.h>
#include <vector>

namespace poet {

class XDMFWriter {
public:
  XDMFWriter(const std::string &outputPath, const std::string &refh5path,
             double origin_y = 0.0, double origin_x = 0.0,
             double spacing_y = 1.0, double spacing_x = 1.0);

  XDMFWriter(const std::string &outputPath, const std::string &refh5path,
             const std::vector<double> &origin,
             const std::vector<double> &spacing);

  ~XDMFWriter() = default;

  void addIteration(uint32_t iteration, double simTime,
                    const std::vector<std::string> &species, uint32_t rows,
                    uint32_t cols);

  void addIteration(uint32_t iteration, double simTime,
                    const std::vector<std::string> &species,
                    const std::vector<uint32_t> &dims);

  void addIteration(uint32_t iteration, double simTime,
                    const std::vector<std::string> &species, uint32_t cells);

  void save();

private:
  struct IterationRecord {
    uint32_t iteration;
    double simTime;
    std::vector<std::string> species;
    std::vector<uint32_t> dims;
  };

  std::string outputPath_;
  std::string refh5path_;
  std::vector<double> origin_;
  std::vector<double> spacing_;
  std::vector<IterationRecord> records_;
};

} // namespace poet
