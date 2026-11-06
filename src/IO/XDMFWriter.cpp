#include "XDMFWriter.hpp"

#include <filesystem>
#include <stdexcept>
#include <string>

namespace poet {

XDMFWriter::XDMFWriter(const std::string &outputPath,
                       const std::string &refh5path, double origin_y,
                       double origin_x, double spacing_y, double spacing_x)
    : outputPath_(outputPath), refh5path_(refh5path),
      origin_({origin_y, origin_x}), spacing_({spacing_y, spacing_x}) {
  std::filesystem::path p(outputPath);
  if (p.has_parent_path()) {
    std::filesystem::create_directories(p.parent_path());
  }
}

XDMFWriter::XDMFWriter(const std::string &outputPath,
                       const std::string &refh5path,
                       const std::vector<double> &origin,
                       const std::vector<double> &spacing)
    : outputPath_(outputPath), refh5path_(refh5path),
      origin_(origin), spacing_(spacing) {
  std::filesystem::path p(outputPath);
  if (p.has_parent_path()) {
    std::filesystem::create_directories(p.parent_path());
  }
}

void XDMFWriter::addIteration(uint32_t iteration, double simTime,
                             const std::vector<std::string> &species,
                             uint32_t rows, uint32_t cols) {
  records_.push_back({iteration, simTime, species, {rows, cols}});
}

void XDMFWriter::addIteration(uint32_t iteration, double simTime,
                             const std::vector<std::string> &species,
                             const std::vector<uint32_t> &dims) {
  records_.push_back({iteration, simTime, species, dims});
}

void XDMFWriter::addIteration(uint32_t iteration, double simTime,
                             const std::vector<std::string> &species,
                             uint32_t cells) {
  records_.push_back({iteration, simTime, species, {cells}});
}

void XDMFWriter::save() {
  tinyxml2::XMLDocument doc;
  doc.InsertEndChild(doc.NewDeclaration());
  doc.InsertEndChild(doc.NewComment(
      " ParaView: In 'Open Data With...', select 'XDMF Reader' (not Xdmf3Reader) "));

  tinyxml2::XMLElement *root = doc.NewElement("Xdmf");
  root->SetAttribute("Version", "3.0");
  doc.InsertEndChild(root);

  tinyxml2::XMLElement *domain = doc.NewElement("Domain");
  root->InsertEndChild(domain);

  tinyxml2::XMLElement *gridCollection = doc.NewElement("Grid");
  gridCollection->SetAttribute("Name", "Chemical_Evolution");
  gridCollection->SetAttribute("GridType", "Collection");
  gridCollection->SetAttribute("CollectionType", "Temporal");
  domain->InsertEndChild(gridCollection);

  size_t total_steps = records_.size();

  for (size_t i = 0; i < records_.size(); ++i) {
    const auto &rec = records_[i];
    std::string iterName = "iteration_" + std::to_string(rec.iteration);

    tinyxml2::XMLElement *grid = doc.NewElement("Grid");
    grid->SetAttribute("Name", iterName.c_str());
    grid->SetAttribute("GridType", "Uniform");

    tinyxml2::XMLElement *time = doc.NewElement("Time");
    time->SetAttribute("Value", std::to_string(rec.simTime).c_str());
    grid->InsertEndChild(time);

    tinyxml2::XMLElement *topology = doc.NewElement("Topology");
    tinyxml2::XMLElement *geometry = doc.NewElement("Geometry");

    std::string spatialDimsStr;
    for (size_t d = 0; d < rec.dims.size(); ++d) {
      if (d > 0) {
        spatialDimsStr += " ";
      }
      spatialDimsStr += std::to_string(rec.dims[d]);
    }

    if (rec.dims.size() == 1) {
      topology->SetAttribute("TopologyType", "1DCoRectMesh");
      topology->SetAttribute("Dimensions", spatialDimsStr.c_str());
      geometry->SetAttribute("GeometryType", "ORIGIN_DX");

      double ox = origin_.empty() ? 0.0 : origin_[0];
      double sx = spacing_.empty() ? 1.0 : spacing_[0];

      tinyxml2::XMLElement *origin = doc.NewElement("DataItem");
      origin->SetAttribute("Dimensions", "1");
      origin->SetAttribute("NumberType", "Float");
      origin->SetAttribute("Format", "XML");
      origin->SetText(std::to_string(ox).c_str());
      geometry->InsertEndChild(origin);

      tinyxml2::XMLElement *spacing = doc.NewElement("DataItem");
      spacing->SetAttribute("Dimensions", "1");
      spacing->SetAttribute("NumberType", "Float");
      spacing->SetAttribute("Format", "XML");
      spacing->SetText(std::to_string(sx).c_str());
      geometry->InsertEndChild(spacing);
    } else if (rec.dims.size() == 2) {
      topology->SetAttribute("TopologyType", "2DCoRectMesh");
      topology->SetAttribute("Dimensions", spatialDimsStr.c_str());
      geometry->SetAttribute("GeometryType", "ORIGIN_DXDY");

      double oy = origin_.size() > 0 ? origin_[0] : 0.0;
      double ox = origin_.size() > 1 ? origin_[1] : 0.0;
      double sy = spacing_.size() > 0 ? spacing_[0] : 1.0;
      double sx = spacing_.size() > 1 ? spacing_[1] : 1.0;

      tinyxml2::XMLElement *origin = doc.NewElement("DataItem");
      origin->SetAttribute("Dimensions", "2");
      origin->SetAttribute("NumberType", "Float");
      origin->SetAttribute("Format", "XML");
      origin->SetText((std::to_string(oy) + " " + std::to_string(ox)).c_str());
      geometry->InsertEndChild(origin);

      tinyxml2::XMLElement *spacing = doc.NewElement("DataItem");
      spacing->SetAttribute("Dimensions", "2");
      spacing->SetAttribute("NumberType", "Float");
      spacing->SetAttribute("Format", "XML");
      spacing->SetText((std::to_string(sy) + " " + std::to_string(sx)).c_str());
      geometry->InsertEndChild(spacing);
    } else if (rec.dims.size() == 3) {
      topology->SetAttribute("TopologyType", "3DCoRectMesh");
      topology->SetAttribute("Dimensions", spatialDimsStr.c_str());
      geometry->SetAttribute("GeometryType", "ORIGIN_DXDYDZ");

      double oz = origin_.size() > 0 ? origin_[0] : 0.0;
      double oy = origin_.size() > 1 ? origin_[1] : 0.0;
      double ox = origin_.size() > 2 ? origin_[2] : 0.0;
      double sz = spacing_.size() > 0 ? spacing_[0] : 1.0;
      double sy = spacing_.size() > 1 ? spacing_[1] : 1.0;
      double sx = spacing_.size() > 2 ? spacing_[2] : 1.0;

      tinyxml2::XMLElement *origin = doc.NewElement("DataItem");
      origin->SetAttribute("Dimensions", "3");
      origin->SetAttribute("NumberType", "Float");
      origin->SetAttribute("Format", "XML");
      origin->SetText((std::to_string(oz) + " " + std::to_string(oy) + " " + std::to_string(ox)).c_str());
      geometry->InsertEndChild(origin);

      tinyxml2::XMLElement *spacing = doc.NewElement("DataItem");
      spacing->SetAttribute("Dimensions", "3");
      spacing->SetAttribute("NumberType", "Float");
      spacing->SetAttribute("Format", "XML");
      spacing->SetText((std::to_string(sz) + " " + std::to_string(sy) + " " + std::to_string(sx)).c_str());
      geometry->InsertEndChild(spacing);
    }

    grid->InsertEndChild(topology);
    grid->InsertEndChild(geometry);

    size_t total_rank = 1 + rec.dims.size();
    std::string hdfDimsStr = std::to_string(total_steps) + " " + spatialDimsStr;

    std::string slabOffset = std::to_string(i);
    std::string slabStride = "1";
    std::string slabCount = "1";
    for (size_t d = 0; d < rec.dims.size(); ++d) {
      slabOffset += " 0";
      slabStride += " 1";
      slabCount += " " + std::to_string(rec.dims[d]);
    }
    std::string slabDef = slabOffset + " " + slabStride + " " + slabCount;

    for (const auto &spec : rec.species) {
      tinyxml2::XMLElement *attribute = doc.NewElement("Attribute");
      attribute->SetAttribute("Name", spec.c_str());
      attribute->SetAttribute("AttributeType", "Scalar");
      attribute->SetAttribute("Center", "Node");

      tinyxml2::XMLElement *slabItem = doc.NewElement("DataItem");
      slabItem->SetAttribute("ItemType", "HyperSlab");
      slabItem->SetAttribute("Dimensions", spatialDimsStr.c_str());
      slabItem->SetAttribute("Type", "HyperSlab");

      tinyxml2::XMLElement *defItem = doc.NewElement("DataItem");
      std::string defDimStr = "3 " + std::to_string(total_rank);
      defItem->SetAttribute("Dimensions", defDimStr.c_str());
      defItem->SetAttribute("Format", "XML");
      defItem->SetText(slabDef.c_str());
      slabItem->InsertEndChild(defItem);

      tinyxml2::XMLElement *hdfItem = doc.NewElement("DataItem");
      hdfItem->SetAttribute("Format", "HDF");
      hdfItem->SetAttribute("DataType", "Float");
      hdfItem->SetAttribute("Precision", "8");
      hdfItem->SetAttribute("Dimensions", hdfDimsStr.c_str());
      hdfItem->SetText((refh5path_ + ":/Species/" + spec).c_str());
      slabItem->InsertEndChild(hdfItem);

      attribute->InsertEndChild(slabItem);
      grid->InsertEndChild(attribute);
    }

    gridCollection->InsertEndChild(grid);
  }

  auto err = doc.SaveFile(outputPath_.c_str());
  if (err != tinyxml2::XML_SUCCESS) {
    throw std::runtime_error("Failed to save XDMF file: " + outputPath_);
  }
}

} // namespace poet
