/*
** Copyright (C) 2018-2021 Alexander Lindemann, Max Luebke (University of
** Potsdam)
**
** Copyright (C) 2018-2022 Marco De Lucia, Max Luebke (GFZ Potsdam)
**
** Copyright (C) 2023-2024 Marco De Lucia (GFZ Potsdam), Max Luebke (University
** of Potsdam)
**
** POET is free software; you can redistribute it and/or modify it under the
** terms of the GNU General Public License as published by the Free Software
** Foundation; either version 2 of the License, or (at your option) any later
** version.
**
** POET is distributed in the hope that it will be useful, but WITHOUT ANY
** WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
** A PARTICULAR PURPOSE. See the GNU General Public License for more details.
**
** You should have received a copy of the GNU General Public License along with
** this program; if not, write to the Free Software Foundation, Inc., 51
** Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

#include "Base/Macros.hpp"
#include "Base/RInsidePOET.hpp"
#include "Core/SimulationMaster.hpp"
#include "Core/SimulationWorker.hpp"
#include "IO/CommandLineParser.hpp"

#include <iostream>
#include <mpi.h>
#include <poet.hpp>

int main(int argc, char *argv[]) {
  MPI_Init(&argc, &argv);

  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  // Initialize embedded R runtime before instantiating Rcpp types
  poet::RInsidePOET::getInstance();

  if (rank == 0) {
    MSG("Running POET version " + std::string(poet_version));
  }

  RuntimeParameters params;
  auto parse_res =
      poet::CommandLineParser::parse(argc, argv, params, rank);

  if (parse_res != poet::CommandLineParser::ParseResult::OK) {
    MPI_Finalize();
    return (parse_res == poet::CommandLineParser::ParseResult::HELP) ? 0 : 1;
  }

  try {
    if (rank == 0) {
      poet::SimulationMaster master(MPI_COMM_WORLD);
      master.initialize(params);
      master.run();
      master.finalize();
      MSG("done, bye!");
    } else {
      poet::SimulationWorker worker(MPI_COMM_WORLD);
      worker.initialize(params);
      worker.run();
    }
  } catch (const std::exception &e) {
    ERRMSG("Process " + std::to_string(rank) + " error: " + e.what());
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  MSG("finished, cleanup of process " + std::to_string(rank));
  MPI_Finalize();
  return 0;
}
