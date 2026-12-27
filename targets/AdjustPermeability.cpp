// AdjustPermeability
//
// Recovers a permeability function K(y) from the saturation field of a reference simulation with a known permeability.
// The algorithm, its .json directives and its output files are described in TSFAdjustPermeability.h.
//
// Usage: AdjustPermeability [input.json]   (default AdjustPermeability6.json, the 6-point case; read from INPUTDIR)
// AdjustPermeability6TopRow.json: the same case with an independent permeability in the topmost row of elements

#include "TSFAdjustPermeability.h"
#include "TSFProblemData.h"
#include "pzlog.h"

#include <string>

int main(int argc, char *const argv[]) {
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG(std::string(INPUTDIR) + "/subFlow-log.cfg");
#endif
  const std::string inputFile = argc > 1 ? argv[1] : "AdjustPermeability6.json";
  TSFProblemData simData;
  simData.ReadJSONFile(inputFile);
  TSFAdjustPermeability adjust(inputFile, simData);
  return adjust.Run();
}
