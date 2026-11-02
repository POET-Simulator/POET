#include "XDMFWriter.hpp"

#include <filesystem>
#include <stdexcept>
#include <string>

namespace poet {

XDMFWriter::XDMFWriter(const std::string &outputPath,
                       const std::string &refh5path, double origin_y,
                       double origin_x, double spacing_y, double spacing_x)
    : outputPath_(outputPath), refh5path_(refh5path), origin_y_(origin_y),
      origin_x_(origin_x), spacing_y_(spacing_y), spacing_x_(spacing_x) {
  std::filesystem::path p(outputPath);
  if (p.has_parent_path()) {
    std::filesystem::create_directories(p.parent_path());
  }

  doc_.InsertEndChild(doc_.NewDeclaration());

  tinyxml2::XMLElement *root = doc_.NewElement("Xdmf");
  root->SetAttribute("Version", "3.0");
  doc_.InsertEndChild(root);

  tinyxml2::XMLElement *domain = doc_.NewElement("Domain");
  root->InsertEndChild(domain);

  gridCollection_ = doc_.NewElement("Grid");
  gridCollection_->SetAttribute("Name", "Chemical_Evolution");
  gridCollection_->SetAttribute("GridType", "Collection");
  gridCollection_->SetAttribute("CollectionType", "Temporal");
  domain->InsertEndChild(gridCollection_);
}

void XDMFWriter::addIteration(uint32_t iteration, double simTime,
                             const std::vector<std::string> &species,
                             uint32_t rows, uint32_t cols) {
  std::string iterName = "iteration_" + std::to_string(iteration);

  tinyxml2::XMLElement *grid = doc_.NewElement("Grid");
  grid->SetAttribute("Name", iterName.c_str());
  grid->SetAttribute("GridType", "Uniform");

  tinyxml2::XMLElement *time = doc_.NewElement("Time");
  time->SetAttribute("Value", std::to_string(simTime).c_str());
  grid->InsertEndChild(time);

  tinyxml2::XMLElement *topology = doc_.NewElement("Topology");
  topology->SetAttribute("TopologyType", "2DCoRectMesh");
  std::string dimsStr = std::to_string(rows) + " " + std::to_string(cols);
  topology->SetAttribute("Dimensions", dimsStr.c_str());
  grid->InsertEndChild(topology);

  tinyxml2::XMLElement *geometry = doc_.NewElement("Geometry");
  geometry->SetAttribute("GeometryType", "ORIGIN_DXDY");

  tinyxml2::XMLElement *origin = doc_.NewElement("DataItem");
  origin->SetAttribute("Dimensions", "2");
  origin->SetAttribute("NumberType", "Float");
  origin->SetAttribute("Format", "XML");
  origin->SetText((std::to_string(origin_y_) + " " + std::to_string(origin_x_)).c_str());
  geometry->InsertEndChild(origin);

  tinyxml2::XMLElement *spacing = doc_.NewElement("DataItem");
  spacing->SetAttribute("Dimensions", "2");
  spacing->SetAttribute("NumberType", "Float");
  spacing->SetAttribute("Format", "XML");
  spacing->SetText((std::to_string(spacing_y_) + " " + std::to_string(spacing_x_)).c_str());
  geometry->InsertEndChild(spacing);

  grid->InsertEndChild(geometry);

  for (const auto &spec : species) {
    std::string hdfPath = "/iteration_" + std::to_string(iteration) + "/" + spec;

    tinyxml2::XMLElement *attribute = doc_.NewElement("Attribute");
    attribute->SetAttribute("Name", spec.c_str());
    attribute->SetAttribute("AttributeType", "Scalar");
    attribute->SetAttribute("Center", "Node");

    tinyxml2::XMLElement *dataItem = doc_.NewElement("DataItem");
    dataItem->SetAttribute("Format", "HDF");
    dataItem->SetAttribute("DataType", "Float");
    dataItem->SetAttribute("Precision", "8");
    dataItem->SetAttribute("Dimensions", dimsStr.c_str());
    dataItem->SetText((refh5path_ + ":" + hdfPath).c_str());

    attribute->InsertEndChild(dataItem);
    grid->InsertEndChild(attribute);
  }

  gridCollection_->InsertEndChild(grid);
}

void XDMFWriter::save() {
  tinyxml2::XMLError eResult = doc_.SaveFile(outputPath_.c_str());
  if (eResult != tinyxml2::XML_SUCCESS) {
    throw std::runtime_error("Error saving XDMF XML file: " +
                             std::to_string(eResult));
  }
}

} // namespace poet
