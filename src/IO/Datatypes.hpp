#pragma once

#include <cstdint>
#include <DataStructures/Field.hpp>

struct Checkpoint_s {
  poet::Field &chemField;
  poet::Field &transField;
  uint32_t iteration{0};
  double simTime{0.0};
};