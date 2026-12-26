// map-dye
//
// Maps a dye-penetration image (black = dye, white = no dye) onto a piecewise constant (discontinuous, order 0)
// approximation space built on the mesh of a subFlow .json input file, and writes it to a VTK file,
// <input>-output/<DyeVTKFile>.0.vtk. The algorithm and its .json directives are described in TSFDyeMap.h.
//
// Usage: map-dye [input.json]   (default Mapdye.json, read from INPUTDIR)

#include "TSFDyeMap.h"
#include "TSFProblemData.h"
#include "pzlog.h"

#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char *const argv[]) {
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG(std::string(INPUTDIR) + "/subFlow-log.cfg");
#endif
  const std::string inputFile = argc > 1 ? argv[1] : "Mapdye.json";
  TSFProblemData simData;
  simData.ReadJSONFile(inputFile);
  try {
    TSFDyeMap dyeMap(inputFile, simData);
    dyeMap.WriteVTK();
  } catch (std::runtime_error &e) {
    std::cerr << "map-dye: " << e.what() << std::endl;
    return 1;
  }
  return 0;
}
