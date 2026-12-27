#pragma once

#include "TSFProblemData.h"

#include <cstdint>
#include <string>
#include <vector>

/**
 * @brief Recovers a permeability function K(y) from a reference saturation field.
 *
 * The reservoir has a single permeability function, shared by all domains, parameterised by n interpolation
 * points y_1 < ... < y_n (equally spaced in "YRange"); ln K is interpolated linearly between them
 * (TSFProblemData::TReservoirProperties::TVariablePermeability). The unknowns are theta_i = ln K(y_i).
 *
 * With "TopRowSpecial": true in "PermeabilityAdjustment" the topmost row of elements has its own permeability, which is
 * one more unknown, theta_{n+1}. Its initial value is "TopRowInitialK", by default the one of the last interpolation
 * point. The reference permeability can have such a row as well: "TopRowK" in "VariablePermeability".
 * One thin row has little influence on the saturation, so "EigenCutoff" has to be small (1e-10) to adjust it.
 *
 *  1. Run the configuration of the .json input with the permeability given in
 *     "ReservoirProperties": {"VariablePermeability": ...} and keep the final saturation as reference.
 *  2. Starting again from the uniform initial saturation, run the simulation with the initial guess
 *     ("InitialK" of the "PermeabilityAdjustment" block, interpolated with "NPoints" points).
 *  3. Error norm: E = sum_i V_i (S_i - Sref_i)^2 / sum_i V_i  (volume weighted, normalised by the total volume).
 *  4. Derivatives of the saturations (and therefore of E) with respect to theta by forward differences.
 *     Points listed in "FixedPoints" (indices from 0, or "bottom"/"top") keep their initial value.
 *  5./6. Gauss-Newton (Levenberg-Marquardt damped) updates of theta with a backtracking line search,
 *     until the norm of dE/dtheta drops below "GradientTolerance", or until E decreases by less than
 *     "StagnationTolerance" (relative) in "StagnationIterations" consecutive updates.
 *     Directions of theta the saturation does not depend on (eigenvalue of J^T J below "EigenCutoff") are not updated.
 *  7. Post-processing, with <prefix> the name of the input file without ".json":
 *     <prefix>-result.vtk   reference, adjusted, initial-guess and difference saturations, reference/adjusted K
 *     <prefix>-iteration.<n>.vtk  dye fraction 1 - S and ln K after adjustment n (n = 0: initial guess), written
 *                           during the iterations; ParaView opens them as a series
 *     <prefix>-history.txt  error, gradient norm and K at the interpolation points per iteration
 *     <prefix>-profile.txt  K(y) of the reference, the initial guess and the adjusted function
 *
 * Instead of the reference run of step 1, a dye distribution can be given with SetTargetDye. The simulated dye is the
 * fluid injected with saturation 0, so the dye fraction of a cell is 1 - S. "VariablePermeability" is not needed then
 * (so "NPoints" and "YRange" are required in "PermeabilityAdjustment"), and the fields of <prefix>-result.vtk are the
 * target, obtained, initial-guess and difference dye fractions and the adjusted/initial-guess K.
 */
class TSFAdjustPermeability {
public:
  using TVarK = TSFProblemData::TReservoirProperties::TVariablePermeability;

  /// Settings of the inverse problem (the permeability fit), as opposed to TSFProblemData, which describes the
  /// forward problem solved by every simulation run.
  ///
  /// Filled once by ReadSettings from the "PermeabilityAdjustment" block of the input file (keys not given keep
  /// the defaults below) and then used read-only. The fields fall into three groups:
  ///  - what is adjusted: the interpolation points of ln K(y) (fNPoints, fYMin/fYMax, fPointY), the initial guess
  ///    (fInitialK) and the points kept at their initial value (fFixed). The unknowns are theta[j] = ln K(fPointY[j]);
  ///  - how a Gauss-Newton update is computed: finite-difference step (fFDPerturbation), truncation of unidentifiable
  ///    eigen-directions of J^T J (fEigenCutoff), step limit (fMaxLogStep) and line search (fMaxLineSearch);
  ///  - when to stop: fMaxIterations, fErrorTolerance, fGradientTolerance and the stagnation test
  ///    (fStagnationTolerance, fStagnationIterations).
  struct TSettings {
    int fNPoints = 2;                 // interpolation points of the adjusted ln K(y)
    REAL fYMin = 0.0, fYMax = 1.0;    // their range; default: range of the reference function
    std::vector<REAL> fPointY;        // y of each interpolation point, equally spaced in [fYMin, fYMax]
    bool fTopRowSpecial = false;      // independent permeability of the topmost row of elements
    REAL fTopRowY = 0.0;              // bottom of that row
    std::vector<REAL> fInitialK;      // initial guess, one value per unknown (the top row comes last)
    std::vector<bool> fFixed;         // unknowns kept at their initial value
    int fMaxIterations = 20;
    REAL fGradientTolerance = 1.0e-8; // on ||dE/dtheta||, theta = ln K
    REAL fErrorTolerance = 1.0e-14;   // stop as well when E itself is this small
    REAL fFDPerturbation = 1.0e-2;    // forward-difference step in ln K (1%)
    REAL fMaxLogStep = 1.0;           // largest change of ln K in one update
    int fMaxLineSearch = 6;
    REAL fEigenCutoff = 1.0e-3;       // eigenvalues of J^T J below cutoff * largest are treated as zero
    REAL fStagnationTolerance = 1.0e-3; // relative decrease of E per accepted update counted as stagnation
    int fStagnationIterations = 2;      // stop after this many consecutive stagnating updates (0: never)
  };

  /// Saturation field (and what is needed to weigh and plot it) at the end of a forward run
  struct TForwardResult {
    std::vector<REAL> fSaturation;
    std::vector<REAL> fVolume;
    std::vector<REAL> fKappa; // permeability
    std::vector<int64_t> fGeoIndex; // geometric element index
  };

  /// Read the settings from inputFile. simData must have been read from the same file; its variable permeability is
  /// modified by Run.
  TSFAdjustPermeability(const std::string &inputFile, TSFProblemData &simData);

  /// Fit to this dye fraction (indexed by the geometric element index) instead of running a reference simulation
  void SetTargetDye(const std::vector<REAL> &dye) { fTargetDye = dye; }

  /// Adjust the permeability and write the results. Returns 0: converged, 1: invalid input, 2: not converged
  int Run();

private:
  bool HasTarget() const { return !fTargetDye.empty(); }

  /// Read the "PermeabilityAdjustment" block of the input file
  void ReadSettings(const std::string &filename);

  /// Number of unknowns: the interpolation points and, with TopRowSpecial, the permeability of the top row
  int NUnknowns() const { return fSettings.fNPoints + (fSettings.fTopRowSpecial ? 1 : 0); }

  /// The permeability function with ln K = theta
  TVarK MakeFunction(const std::vector<REAL> &theta) const;

  /// Label of unknown j, e.g. "point 3 (y=0.48)" or "top row (y>0.79)", for the console and history output
  std::string PointName(int j) const;

  /// Print K = exp(theta) of each unknown
  void PrintPoints(const std::vector<REAL> &theta) const;

  /// Run the full simulation from the uniform initial saturation with the permeability currently stored in fSimData
  TForwardResult RunForward(const std::string &label);

  /// Run the full simulation with the permeability MakeFunction(theta)
  TForwardResult Evaluate(const std::vector<REAL> &theta, const std::string &label);

  /// The target dye as a saturation field, in the cell ordering of the given run
  TForwardResult TargetResult(const TForwardResult &run) const;

  /// Steps 3-6: Gauss-Newton iterations on fTheta; returns whether they converged
  bool Iterate(const std::vector<int> &active);

  /// Write the dye fraction and ln K of the current run to <prefix>-iteration.<iteration>.vtk
  void WriteIterationVTK(int iteration);

  /// Step 7: print the adjusted function and write the profile and VTK files
  void PostProcess(bool converged);

  TSFProblemData &fSimData;
  TSettings fSettings;
  TVarK fRefFunction; // permeability of the reference run
  std::string fPrefix; // of the output files
  std::vector<REAL> fTargetDye;

  std::vector<REAL> fTheta, fTheta0; // unknowns ln K: current and initial guess
  TForwardResult fReference, fInitialGuess, fCurrent;
  REAL fError = 0.0; // error norm of fCurrent
};
