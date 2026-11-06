#include "IO/Datatypes.hpp"
#include <cstdint>
#include <exception>
#include <filesystem>
#include <highfive/H5Easy.hpp>
#include <iostream>

int write_checkpoint(const std::string &file_path, const struct Checkpoint_s &checkpoint) {
  try {
    std::filesystem::path p(file_path);
    if (p.has_parent_path()) {
      std::filesystem::create_directories(p.parent_path());
    }

    H5Easy::File file(file_path, H5Easy::File::Overwrite);

    H5Easy::dump(file, "/Meta/Iteration", checkpoint.iteration);
    H5Easy::dump(file, "/Meta/SimTime", checkpoint.simTime);

    H5Easy::dump(file, "/Grid/Chemistry/Names", checkpoint.chemField.GetProps());
    H5Easy::dump(file, "/Grid/Chemistry/Data", checkpoint.chemField.As2DVector());

    H5Easy::dump(file, "/Grid/Transport/Names", checkpoint.transField.GetProps());
    H5Easy::dump(file, "/Grid/Transport/Data", checkpoint.transField.As2DVector());

    return 0;
  } catch (const std::exception &e) {
    std::cerr << "Error writing checkpoint to " << file_path << ": " << e.what()
              << std::endl;
    return -1;
  }
}

int read_checkpoint(const std::string &file_path, struct Checkpoint_s &checkpoint) {
  try {
    H5Easy::File file(file_path, H5Easy::File::ReadOnly);

    checkpoint.iteration = H5Easy::load<uint32_t>(file, "/Meta/Iteration");
    if (file.exist("/Meta/SimTime")) {
      checkpoint.simTime = H5Easy::load<double>(file, "/Meta/SimTime");
    }

    if (file.exist("/Grid/Chemistry/Data")) {
      checkpoint.chemField = H5Easy::load<std::vector<std::vector<double>>>(
          file, "/Grid/Chemistry/Data");
    } else if (file.exist("/Grid/Chemistry")) {
      // Backwards compatibility with previous prototype
      checkpoint.chemField = H5Easy::load<std::vector<std::vector<double>>>(
          file, "/Grid/Chemistry");
    }

    if (file.exist("/Grid/Transport/Data")) {
      checkpoint.transField = H5Easy::load<std::vector<std::vector<double>>>(
          file, "/Grid/Transport/Data");
    }

    return 0;
  } catch (const std::exception &e) {
    std::cerr << "Error reading checkpoint from " << file_path << ": " << e.what()
              << std::endl;
    return -1;
  }
}
