// AdjustPermeabilityDye
//
// Adjusts the permeability function K(y) of the reservoir to a measured dye penetration:
//  1. The dye image ("DyeFile") is mapped onto a piecewise constant discontinuous field on the mesh (TSFDyeMap.h).
//  2. The injected volume is matched to the dye: with the flow rate Q and "DeltaT" of the .json file, the number of
//     time steps is NSteps = round(V / (|Q| DeltaT)), V = sum_e phi_e d_e V_e the pore volume occupied by the dye.
//     The "NSteps" of the .json file is not used.
//  3. ln K at the interpolation points of "PermeabilityAdjustment" is adjusted such that the simulated dye fraction
//     1 - S (the dye is injected with saturation 0) best matches the mapped dye (TSFAdjustPermeability.h).
//
// Output, in <input>-output:
//   <DyeVTKFile>.0.vtk    mapped image
//   <input>-result.vtk    target and obtained dye, their difference, dye of the initial guess, permeabilities
//   <input>-iteration.<n>.vtk  obtained dye and ln K after adjustment n (n = 0: initial guess)
//   <input>-history.txt   error, gradient norm and K at the interpolation points per iteration
//   <input>-profile.txt   K(y) of the initial guess and the adjusted function
//
// Usage: AdjustPermeabilityDye [input.json]   (default AdjustPermeabilityDye.json, read from INPUTDIR)

#include "TSFAdjustPermeability.h"
#include "TSFDyeMap.h"
#include "TSFProblemData.h"
#include "pzlog.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

/// Set the number of time steps such that the injected volume is the given one, keeping flow rate and time step
void MatchInjectedVolume(TSFProblemData &simData, REAL volume) {
  REAL flowrate = 0.0;
  for (auto &bc : simData.fTBoundaryConditions.fBCDarcyMatIdToTypeValue)
    if (bc.second.first == 2) flowrate = bc.second.second; // at most one flow rate condition is supported
  if (!(flowrate < 0.0)) throw std::runtime_error("an imposed flow rate (type 2) with a negative value (injection) is required");
  if (!(volume > 0.0)) throw std::runtime_error("the image has no dye inside the module");

  const REAL dt = simData.fTNumerics.fDt;
  const int nsteps = std::max(1, static_cast<int>(std::lround(volume / (-flowrate * dt))));
  simData.fTNumerics.fNSteps = nsteps;
  std::cout << "Dye pore volume (to be injected): " << volume << " m^3\n"
            << "Flow rate " << -flowrate << " m^3/s, time step " << dt << " s -> " << nsteps << " time steps, "
            << nsteps * dt << " s, injected volume " << -flowrate * nsteps * dt << " m^3" << std::endl;
}

} // namespace

int main(int argc, char *const argv[]) {
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG(std::string(INPUTDIR) + "/subFlow-log.cfg");
#endif
  const std::string inputFile = argc > 1 ? argv[1] : "AdjustPermeabilityDye.json";
  TSFProblemData simData;
  simData.ReadJSONFile(inputFile);
  try {
    const TSFDyeMap dyeMap(inputFile, simData);
    dyeMap.WriteVTK();
    MatchInjectedVolume(simData, dyeMap.DyePoreVolume());

    TSFAdjustPermeability adjust(inputFile, simData);
    adjust.SetTargetDye(dyeMap.DyeFraction());
    return adjust.Run();
  } catch (std::runtime_error &e) {
    std::cerr << "AdjustPermeabilityDye: " << e.what() << std::endl;
    return 1;
  }
}
