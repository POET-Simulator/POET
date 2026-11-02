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
  ~XDMFWriter() = default;

  void addIteration(uint32_t iteration, double simTime,
                    const std::vector<std::string> &species, uint32_t rows,
                    uint32_t cols);

  void save();

private:
  std::string outputPath_;
  std::string refh5path_;
  double origin_y_;
  double origin_x_;
  double spacing_y_;
  double spacing_x_;

  tinyxml2::XMLDocument doc_;
  tinyxml2::XMLElement *gridCollection_{nullptr};
};

} // namespace poet
