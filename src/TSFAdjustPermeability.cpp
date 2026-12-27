#include "TSFAdjustPermeability.h"

#include "TPZGmshReader.h"
#include "TPZMultiphysicsCompMesh.h"
#include "TSFApproxCreator.h"
#include "TSFSFIAnalysis.h"
#include "pzgeoel.h"
#include "pzgmesh.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

using json = nlohmann::json;

namespace {

using TForwardResult = TSFAdjustPermeability::TForwardResult;
using TVarK = TSFAdjustPermeability::TVarK;

TPZGeoMesh *ReadMeshFromGmsh(TSFProblemData &simData) {
  TPZGeoMesh *gmesh = new TPZGeoMesh();
  std::string file_name = std::string(INPUTDIR) + "/" + simData.fTGeometry.fGmshFile;
  TPZGmshReader reader;
  reader.GeometricGmshMesh(file_name, gmesh);
  return gmesh;
}

/// Weighted residual r_i = sqrt(V_i / Vtot) (S_i - Sref_i); the error norm is E = r . r
std::vector<REAL> Residual(const TForwardResult &run, const TForwardResult &ref) {
  if (run.fSaturation.size() != ref.fSaturation.size()) DebugStop();
  REAL vtot = 0.0;
  for (REAL v : ref.fVolume) vtot += v;
  std::vector<REAL> r(ref.fSaturation.size());
  for (size_t i = 0; i < r.size(); i++) r[i] = std::sqrt(ref.fVolume[i] / vtot) * (run.fSaturation[i] - ref.fSaturation[i]);
  return r;
}

REAL ErrorNorm(const std::vector<REAL> &r) {
  REAL e = 0.0;
  for (REAL v : r) e += v * v;
  return e;
}

/// Eigen-decomposition of a small symmetric matrix (cyclic Jacobi). Column k of V is the eigenvector of lambda[k].
void SymmetricEigen(std::vector<std::vector<REAL>> A, std::vector<REAL> &lambda, std::vector<std::vector<REAL>> &V) {
  const int n = static_cast<int>(A.size());
  V.assign(n, std::vector<REAL>(n, 0.0));
  for (int i = 0; i < n; i++) V[i][i] = 1.0;
  for (int sweep = 0; sweep < 100; sweep++) {
    REAL off = 0.0, diag = 0.0;
    for (int p = 0; p < n; p++) {
      diag += A[p][p] * A[p][p];
      for (int q = p + 1; q < n; q++) off += A[p][q] * A[p][q];
    }
    if (off <= 1.0e-30 * diag || off == 0.0) break;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) {
        if (A[p][q] == 0.0) continue;
        const REAL theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
        const REAL t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
        const REAL c = 1.0 / std::sqrt(t * t + 1.0), sn = t * c;
        for (int k = 0; k < n; k++) { // A <- A G
          const REAL akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - sn * akq;
          A[k][q] = sn * akp + c * akq;
        }
        for (int k = 0; k < n; k++) { // A <- G^T A
          const REAL apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - sn * aqk;
          A[q][k] = sn * apk + c * aqk;
        }
        for (int k = 0; k < n; k++) {
          const REAL vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - sn * vkq;
          V[k][q] = sn * vkp + c * vkq;
        }
      }
  }
  lambda.resize(n);
  for (int i = 0; i < n; i++) lambda[i] = A[i][i];
}

int VTKCellType(MElementType type) {
  switch (type) {
  case EPoint: return 1;
  case EOned: return 3;
  case ETriangle: return 5;
  case EQuadrilateral: return 9;
  case ETetraedro: return 10;
  case EPiramide: return 14;
  case EPrisma: return 13;
  case ECube: return 12;
  default: return -1;
  }
}

/// Legacy VTK file with one value per transport cell for each named field
void WriteCellVTK(const std::string &filename, TPZGeoMesh *gmesh, const std::vector<int64_t> &geoIndex,
                  const std::vector<std::pair<std::string, std::vector<REAL>>> &fields) {
  std::ofstream out(filename);
  out << "# vtk DataFile Version 3.0\nAdjustPermeability\nASCII\nDATASET UNSTRUCTURED_GRID\n";
  const int64_t nnodes = gmesh->NNodes();
  out << "POINTS " << nnodes << " double\n" << std::setprecision(15);
  for (int64_t in = 0; in < nnodes; in++) {
    TPZGeoNode &node = gmesh->NodeVec()[in];
    out << node.Coord(0) << " " << node.Coord(1) << " " << node.Coord(2) << "\n";
  }
  const int64_t ncells = geoIndex.size();
  int64_t size = 0;
  for (int64_t gi : geoIndex) size += gmesh->Element(gi)->NCornerNodes() + 1;
  out << "CELLS " << ncells << " " << size << "\n";
  for (int64_t gi : geoIndex) {
    TPZGeoEl *gel = gmesh->Element(gi);
    out << gel->NCornerNodes();
    for (int k = 0; k < gel->NCornerNodes(); k++) out << " " << gel->NodeIndex(k);
    out << "\n";
  }
  out << "CELL_TYPES " << ncells << "\n";
  for (int64_t gi : geoIndex) out << VTKCellType(gmesh->Element(gi)->Type()) << "\n";
  out << "CELL_DATA " << ncells << "\n";
  for (auto &field : fields) {
    out << "SCALARS " << field.first << " double 1\nLOOKUP_TABLE default\n";
    for (REAL v : field.second) out << v << "\n";
  }
}

void PrintFunction(std::ostream &out, const TVarK &varK) {
  for (int i = 0; i < varK.NPoints(); i++)
    out << "    y = " << varK.fY[i] << ": K = " << std::exp(varK.fLogK[i]) << std::endl;
  out << "    (ln K interpolated linearly)" << std::endl;
  if (varK.fHasTopRow) out << "    top row of elements (y > " << varK.fTopRowY << "): K = " << std::exp(varK.fTopRowLogK) << std::endl;
}

/// Dye fraction 1 - S of each cell
std::vector<REAL> Dye(const TForwardResult &run) {
  std::vector<REAL> dye(run.fSaturation.size());
  for (size_t i = 0; i < dye.size(); i++) dye[i] = 1.0 - run.fSaturation[i];
  return dye;
}

std::vector<REAL> ToK(const std::vector<REAL> &theta) {
  std::vector<REAL> K(theta.size());
  for (size_t j = 0; j < theta.size(); j++) K[j] = std::exp(theta[j]);
  return K;
}

} // namespace

TSFAdjustPermeability::TSFAdjustPermeability(const std::string &inputFile, TSFProblemData &simData)
    : fSimData(simData), fRefFunction(simData.fTReservoirProperties.fVariablePermeability) {
  fPrefix = inputFile.substr(inputFile.find_last_of('/') + 1);
  if (fPrefix.size() > 5 && fPrefix.substr(fPrefix.size() - 5) == ".json") fPrefix.resize(fPrefix.size() - 5);
  ReadSettings(inputFile);
}

TVarK TSFAdjustPermeability::MakeFunction(const std::vector<REAL> &theta) const {
  const int n = fSettings.fNPoints;
  TVarK varK;
  varK.fIsVariable = true;
  varK.SetEquallySpaced(fSettings.fYMin, fSettings.fYMax, std::vector<REAL>(theta.begin(), theta.begin() + n));
  if (fSettings.fTopRowSpecial) {
    varK.fHasTopRow = true;
    varK.fTopRowY = fSettings.fTopRowY;
    varK.fTopRowLogK = theta[n];
  }
  return varK;
}

std::string TSFAdjustPermeability::PointName(int j) const {
  std::ostringstream str;
  if (j == fSettings.fNPoints) {
    str << "top row (y>" << fSettings.fTopRowY << ")";
    return str.str();
  }
  str << "point " << j << " (y=" << fSettings.fPointY[j] << ")";
  return str.str();
}

void TSFAdjustPermeability::PrintPoints(const std::vector<REAL> &theta) const {
  const std::vector<REAL> K = ToK(theta);
  for (int j = 0; j < NUnknowns(); j++) std::cout << "    " << PointName(j) << ": K = " << K[j] << std::endl;
}

void TSFAdjustPermeability::ReadSettings(const std::string &filename) {
  std::ifstream file(std::string(INPUTDIR) + "/" + filename);
  json input = json::parse(file, nullptr, true, true);
  json adj = input.contains("PermeabilityAdjustment") ? input["PermeabilityAdjustment"] : json::object();

  // bottom of the top row of elements, for the adjusted and the reference function
  REAL topRowY = 0.0;
  {
    TPZGeoMesh *gmesh = ReadMeshFromGmsh(fSimData);
    topRowY = TSFApproxCreator::TopRowBottom(gmesh, fSimData.fTGeometry.fDimension);
    delete gmesh;
  }
  fRefFunction.fTopRowY = topRowY;

  const TVarK &ref = fRefFunction;
  if (!ref.fIsVariable && !(adj.contains("NPoints") && adj.contains("YRange"))) {
    std::cerr << "AdjustPermeability: without a \"VariablePermeability\", \"NPoints\" and \"YRange\" are required in the "
              << "\"PermeabilityAdjustment\" of " << filename << std::endl;
    DebugStop();
  }
  fSettings.fNPoints = adj.contains("NPoints") ? adj["NPoints"].get<int>() : ref.NPoints();
  if (fSettings.fNPoints < 1) DebugStop();
  const int n = fSettings.fNPoints;
  if (ref.fIsVariable) {
    fSettings.fYMin = ref.fY.front();
    fSettings.fYMax = ref.fY.back();
  }
  if (adj.contains("YRange")) {
    fSettings.fYMin = adj["YRange"][0];
    fSettings.fYMax = adj["YRange"][1];
  }
  if (n > 1 && fSettings.fYMax <= fSettings.fYMin) DebugStop();

  fSettings.fPointY.resize(n);
  for (int j = 0; j < n; j++)
    fSettings.fPointY[j] = n == 1 ? fSettings.fYMin : fSettings.fYMin + (fSettings.fYMax - fSettings.fYMin) * REAL(j) / REAL(n - 1);

  // initial guess: "InitialK" (one value, or NPoints values), "InitialLog10K" (NPoints values),
  // default the constant "K" of the first domain
  if (fSimData.fTGeometry.fDomainNameAndMatId.empty()) DebugStop();
  const int firstMatId = fSimData.fTGeometry.fDomainNameAndMatId.begin()->second;
  fSettings.fInitialK.resize(n);
  for (int j = 0; j < n; j++) {
    REAL k = fSimData.fTReservoirProperties.fPorosityAndPermeability[firstMatId].second;
    if (adj.contains("InitialK")) {
      auto &init = adj["InitialK"];
      if (init.is_array()) {
        if (static_cast<int>(init.size()) != n) DebugStop();
        k = init[j];
      } else {
        k = init;
      }
    } else if (adj.contains("InitialLog10K")) {
      auto &init = adj["InitialLog10K"];
      if (!init.is_array() || static_cast<int>(init.size()) != n) DebugStop();
      k = std::pow(10.0, init[j].get<REAL>());
    }
    if (!(k > 0.0)) DebugStop();
    fSettings.fInitialK[j] = k;
  }

  if (adj.contains("TopRowSpecial")) fSettings.fTopRowSpecial = adj["TopRowSpecial"];
  if (fSettings.fTopRowSpecial) {
    const REAL k = adj.contains("TopRowInitialK") ? adj["TopRowInitialK"].get<REAL>() : fSettings.fInitialK.back();
    if (!(k > 0.0)) DebugStop();
    fSettings.fInitialK.push_back(k);
    fSettings.fTopRowY = topRowY;
  }

  if (adj.contains("MaxIterations")) fSettings.fMaxIterations = adj["MaxIterations"];
  if (adj.contains("GradientTolerance")) fSettings.fGradientTolerance = adj["GradientTolerance"];
  if (adj.contains("ErrorTolerance")) fSettings.fErrorTolerance = adj["ErrorTolerance"];
  if (adj.contains("FDPerturbation")) fSettings.fFDPerturbation = adj["FDPerturbation"];
  if (adj.contains("MaxLogStep")) fSettings.fMaxLogStep = adj["MaxLogStep"];
  if (adj.contains("MaxLineSearch")) fSettings.fMaxLineSearch = adj["MaxLineSearch"];
  if (adj.contains("EigenCutoff")) fSettings.fEigenCutoff = adj["EigenCutoff"];
  if (adj.contains("StagnationTolerance")) fSettings.fStagnationTolerance = adj["StagnationTolerance"];
  if (adj.contains("StagnationIterations")) fSettings.fStagnationIterations = adj["StagnationIterations"];

  // "FixedPoints": [0, "top"] fixes these interpolation points
  fSettings.fFixed.assign(NUnknowns(), false);
  if (adj.contains("FixedPoints")) {
    for (auto &entry : adj["FixedPoints"]) {
      int point = -1;
      if (entry.is_number_integer()) point = entry;
      else if (entry.is_string() && entry.get<std::string>() == "bottom") point = 0;
      else if (entry.is_string() && entry.get<std::string>() == "top") point = n - 1;
      if (point < 0 || point >= n) {
        std::cerr << "AdjustPermeability: invalid entry " << entry << " in FixedPoints (NPoints = " << n << ")" << std::endl;
        DebugStop();
      }
      fSettings.fFixed[point] = true;
    }
  }
}

TForwardResult TSFAdjustPermeability::RunForward(const std::string &label) {
  std::cout << "  forward run [" << label << "]" << std::flush;
  TPZGeoMesh *gmesh = ReadMeshFromGmsh(fSimData);

  TSFApproxCreator approxCreator(gmesh);
  approxCreator.SetProblemData(&fSimData);
  approxCreator.ConfigureDarcySpace();
  approxCreator.AddDarcyMaterials();
  TPZMultiphysicsCompMesh *darcy_cmesh = approxCreator.CreateApproximationSpace();
  approxCreator.BuildTransportCmesh();
  TPZCompMesh *transport_cmesh = approxCreator.GetTransportCmesh();

  TForwardResult result;
  {
    TSFSFIAnalysis sfi(darcy_cmesh, transport_cmesh);
    sfi.SetProblemData(&fSimData);
    sfi.Initialize(); // sets the uniform initial saturation

    std::ofstream log("AdjustPermeability-forward.log");
    const int nsteps = fSimData.fTNumerics.fNSteps;
    const REAL dt = fSimData.fTNumerics.fDt;
    REAL time = 0.0;
    for (int tstep = 1; tstep <= nsteps; tstep++) {
      time += dt;
      sfi.fDarcyAnalysis.SetTime(time);
      sfi.fTransportAnalysis.SetTime(time);
      log << "---- time step " << tstep << " time " << time << std::endl;
      sfi.RunTimeStep(log);
    }

    auto &cells = sfi.fTransportAnalysis.fAlgebraicTransport.fCellsData;
    result.fSaturation = cells.fSaturation;
    result.fVolume = cells.fVolume;
    result.fKappa = cells.fKappa;
    result.fGeoIndex.resize(cells.fGeoIndex.size());
    for (size_t i = 0; i < cells.fGeoIndex.size(); i++) result.fGeoIndex[i] = static_cast<int64_t>(cells.fGeoIndex[i]);
  }

  delete transport_cmesh;
  delete darcy_cmesh;
  delete gmesh;
  std::cout << " done" << std::endl;
  return result;
}

TForwardResult TSFAdjustPermeability::Evaluate(const std::vector<REAL> &theta, const std::string &label) {
  fSimData.fTReservoirProperties.fVariablePermeability = MakeFunction(theta);
  return RunForward(label);
}

TForwardResult TSFAdjustPermeability::TargetResult(const TForwardResult &run) const {
  TForwardResult target = run; // same cells and volumes
  target.fKappa.clear();       // unknown
  for (size_t i = 0; i < run.fGeoIndex.size(); i++) target.fSaturation[i] = 1.0 - fTargetDye.at(run.fGeoIndex[i]);
  return target;
}

int TSFAdjustPermeability::Run() {
  if (!HasTarget() && !fRefFunction.fIsVariable) {
    std::cerr << "AdjustPermeability: no \"VariablePermeability\" in the \"ReservoirProperties\" of " << fPrefix << ".json" << std::endl;
    return 1;
  }
  const int nunk = NUnknowns();
  std::cout << std::setprecision(8);
  std::cout << "Adjusting ln K at " << fSettings.fNPoints << " interpolation points"
            << (fSettings.fTopRowSpecial ? " and in the top row of elements" : "") << std::endl;

  // points that are adjusted (the others stay at their initial value)
  std::vector<int> active;
  for (int j = 0; j < nunk; j++)
    if (!fSettings.fFixed[j]) active.push_back(j);
  if (active.empty()) {
    std::cerr << "AdjustPermeability: all points are fixed, nothing to adjust" << std::endl;
    return 1;
  }
  for (int j = 0; j < nunk; j++)
    if (fSettings.fFixed[j]) std::cout << "Kept fixed: " << PointName(j) << " K = " << fSettings.fInitialK[j] << std::endl;

  // ---- Step 1: reference run with the permeability given in the input file, unless there is a target dye
  if (!HasTarget()) {
    std::cout << "Step 1: reference simulation with" << std::endl;
    PrintFunction(std::cout, fRefFunction);
    fReference = RunForward("reference");
  } else {
    std::cout << "Step 1: the reference is the given dye distribution" << std::endl;
  }

  // ---- Step 2: restart from the uniform initial saturation with the initial guess
  fTheta.resize(nunk);
  for (int j = 0; j < nunk; j++) fTheta[j] = std::log(fSettings.fInitialK[j]);
  fTheta0 = fTheta;
  std::cout << "Step 2: simulation with the initial guess" << std::endl;
  PrintPoints(fTheta);
  fCurrent = Evaluate(fTheta, "initial guess");
  fInitialGuess = fCurrent;
  if (HasTarget()) fReference = TargetResult(fCurrent);

  WriteIterationVTK(0);

  const bool converged = Iterate(active);
  PostProcess(converged);
  return converged ? 0 : 2;
}

bool TSFAdjustPermeability::Iterate(const std::vector<int> &active) {
  const int nunk = NUnknowns();
  const int nact = static_cast<int>(active.size());
  std::vector<REAL> r = Residual(fCurrent, fReference);
  fError = ErrorNorm(r);

  std::ofstream history(fPrefix + "-history.txt");
  history << std::setprecision(10) << "# iteration error gradient_norm";
  for (int j = 0; j < nunk; j++) history << " \"" << PointName(j) << "\"";
  history << std::endl;
  auto WriteHistory = [&](int it, REAL err, REAL gnorm) {
    history << it << " " << err << " " << gnorm;
    for (REAL k : ToK(fTheta)) history << " " << k;
    history << std::endl;
  };

  // ---- Steps 3-6: Gauss-Newton iterations on theta = ln K
  bool converged = false;
  int nstagnant = 0; // consecutive accepted updates that reduced E by less than fStagnationTolerance
  REAL mu = 1.0e-8; // Levenberg-Marquardt damping, relative to the diagonal of J^T J
  for (int iter = 0; iter <= fSettings.fMaxIterations; iter++) {
    std::cout << "\nIteration " << iter << ": error = " << fError << std::endl;
    if (fError <= fSettings.fErrorTolerance) {
      WriteHistory(iter, fError, 0.0);
      std::cout << "Error below tolerance " << fSettings.fErrorTolerance << std::endl;
      converged = true;
      break;
    }

    // Step 4: Jacobian of the weighted residual by forward differences, J[i][j] = dr_i/dtheta_j
    const size_t ncell = r.size();
    std::vector<std::vector<REAL>> J(ncell, std::vector<REAL>(nact, 0.0));
    for (int a = 0; a < nact; a++) {
      const int j = active[a];
      std::vector<REAL> thp = fTheta;
      thp[j] += fSettings.fFDPerturbation;
      const std::vector<REAL> rp = Residual(Evaluate(thp, "d/d " + PointName(j)), fReference);
      for (size_t i = 0; i < ncell; i++) J[i][a] = (rp[i] - r[i]) / fSettings.fFDPerturbation;
    }

    // gradient dE/dtheta = 2 J^T r and Gauss-Newton matrix J^T J
    std::vector<REAL> JTr(nact, 0.0);
    std::vector<std::vector<REAL>> JTJ(nact, std::vector<REAL>(nact, 0.0));
    for (size_t i = 0; i < ncell; i++)
      for (int a = 0; a < nact; a++) {
        JTr[a] += J[i][a] * r[i];
        for (int b = 0; b < nact; b++) JTJ[a][b] += J[i][a] * J[i][b];
      }
    REAL gnorm = 0.0;
    for (int a = 0; a < nact; a++) gnorm += 4.0 * JTr[a] * JTr[a];
    gnorm = std::sqrt(gnorm);
    std::cout << "  ||dE/d ln K|| = " << gnorm;
    std::cout << std::endl;
    for (int a = 0; a < nact; a++) std::cout << "    dE/d ln K(" << PointName(active[a]) << ") = " << 2.0 * JTr[a] << std::endl;
    WriteHistory(iter, fError, gnorm);

    if (gnorm < fSettings.fGradientTolerance) {
      std::cout << "Gradient below tolerance " << fSettings.fGradientTolerance << std::endl;
      converged = true;
      break;
    }
    if (iter == fSettings.fMaxIterations) break;

    // Step 5/6: Gauss-Newton step dtheta = -(J^T J)^+ J^T r, with a truncated eigen-decomposition so that
    // combinations of points the saturation does not depend on are left unchanged, plus
    // Levenberg-Marquardt damping (mu) and a backtracking line search.
    std::vector<REAL> lambda;
    std::vector<std::vector<REAL>> V;
    SymmetricEigen(JTJ, lambda, V);
    const REAL lmax = *std::max_element(lambda.begin(), lambda.end());
    if (nact > 1) {
      std::cout << "  eigen-directions, components on the active points:";
      for (int a = 0; a < nact; a++) std::cout << " " << active[a];
      std::cout << std::endl;
    }
    for (int k = 0; k < nact && nact > 1; k++) {
      const bool dropped = lambda[k] <= fSettings.fEigenCutoff * lmax;
      std::cout << "  eigen-direction ";
      for (int a = 0; a < nact; a++) std::cout << (a ? " " : "") << std::setprecision(3) << V[a][k];
      std::cout << std::setprecision(8);
      std::cout << "  eigenvalue ratio " << lambda[k] / lmax << (dropped ? "  -> not identifiable, kept fixed" : "") << std::endl;
    }
    bool accepted = false;
    const REAL Eold = fError;
    for (int attempt = 0; attempt < 4 && !accepted; attempt++) {
      std::vector<REAL> dtheta(nunk, 0.0); // full length, zero for the fixed points
      for (int k = 0; k < nact; k++) {
        if (lambda[k] <= fSettings.fEigenCutoff * lmax) continue;
        REAL proj = 0.0;
        for (int a = 0; a < nact; a++) proj += V[a][k] * JTr[a];
        // each direction is limited separately, so that a weakly determined one (such as the top row), whose step is
        // often very large, does not shorten the step along the others
        const REAL coef = std::clamp(-proj / (lambda[k] + mu * lmax), -fSettings.fMaxLogStep, fSettings.fMaxLogStep);
        for (int a = 0; a < nact; a++) dtheta[active[a]] += coef * V[a][k];
      }
      REAL maxstep = 0.0;
      for (REAL d : dtheta) maxstep = std::max(maxstep, std::fabs(d));
      if (maxstep == 0.0) break;
      if (maxstep > fSettings.fMaxLogStep)
        for (REAL &d : dtheta) d *= fSettings.fMaxLogStep / maxstep;

      REAL alpha = 1.0;
      for (int ls = 0; ls < fSettings.fMaxLineSearch; ls++, alpha *= 0.5) {
        std::vector<REAL> thnew(nunk);
        for (int a = 0; a < nunk; a++) thnew[a] = fTheta[a] + alpha * dtheta[a];
        TForwardResult trial = Evaluate(thnew, "update, step " + std::to_string(alpha));
        std::vector<REAL> rnew = Residual(trial, fReference);
        const REAL Enew = ErrorNorm(rnew);
        std::cout << "  step " << alpha << ": error " << Enew << std::endl;
        if (Enew < fError) {
          fTheta = thnew;
          fCurrent = std::move(trial);
          r = std::move(rnew);
          fError = Enew;
          accepted = true;
          mu = std::max(mu / 10.0, 1.0e-12);
          break;
        }
      }
      if (!accepted) mu = std::max(mu * 100.0, 1.0e-4); // shorter, more gradient-like step
    }
    if (!accepted) {
      std::cout << "No update decreases the error any further; stopping." << std::endl;
      break;
    }
    std::cout << "  updated K at the interpolation points:" << std::endl;
    PrintPoints(fTheta);
    WriteIterationVTK(iter + 1);

    // stagnation: the error no longer decreases significantly from one update to the next
    const REAL decrease = (Eold - fError) / Eold;
    nstagnant = decrease < fSettings.fStagnationTolerance ? nstagnant + 1 : 0;
    if (fSettings.fStagnationIterations > 0 && nstagnant >= fSettings.fStagnationIterations) {
      std::cout << "\nError stagnated: relative decrease below " << fSettings.fStagnationTolerance << " in "
                << nstagnant << " consecutive updates; stopping." << std::endl;
      WriteHistory(iter + 1, fError, -1.0);
      converged = true;
      break;
    }
  }
  return converged;
}

void TSFAdjustPermeability::WriteIterationVTK(int iteration) {
  std::vector<REAL> lnK(fCurrent.fKappa.size());
  for (size_t i = 0; i < lnK.size(); i++) lnK[i] = std::log(fCurrent.fKappa[i]);
  const std::string filename = fPrefix + "-iteration." + std::to_string(iteration) + ".vtk";
  TPZGeoMesh *gmesh = ReadMeshFromGmsh(fSimData);
  WriteCellVTK(filename, gmesh, fCurrent.fGeoIndex, {{"Dye", Dye(fCurrent)}, {"LnPermeability", lnK}});
  delete gmesh;
  std::cout << "  wrote " << filename << std::endl;
}

void TSFAdjustPermeability::PostProcess(bool converged) {
  const int nunk = NUnknowns();
  const std::vector<REAL> Kadj = ToK(fTheta);
  fSimData.fTReservoirProperties.fVariablePermeability = MakeFunction(fTheta);
  std::cout << "\n" << (converged ? "Converged" : "Not converged") << ", final error " << fError << std::endl;
  if (HasTarget()) {
    std::cout << "Adjusted K at the interpolation points:" << std::endl;
    for (int j = 0; j < nunk; j++)
      std::cout << "    " << PointName(j) << ": initial " << fSettings.fInitialK[j] << "  adjusted " << Kadj[j]
                << (fSettings.fFixed[j] ? "  (fixed)" : "") << std::endl;
  } else {
    std::cout << "Reference vs adjusted K at the interpolation points:" << std::endl;
    for (int j = 0; j < nunk; j++) {
      // top row: just above its bottom. The reference may be interpolated there, if it has no top row of its own
      TPZManVector<REAL, 3> x = {0.0, fSettings.fTopRowY * (1.0 + 1.0e-6), 0.0};
      const REAL Kref = j < fSettings.fNPoints ? fRefFunction.Interpolate(fSettings.fPointY[j]) : fRefFunction.Evaluate(x);
      std::cout << "    " << PointName(j) << ": reference " << Kref << "  adjusted " << Kadj[j]
                << "  relative difference " << (Kadj[j] - Kref) / Kref << (fSettings.fFixed[j] ? "  (fixed)" : "")
                << std::endl;
    }
  }

  {
    // K(y) of the reference (if any), initial and adjusted functions, sampled over the interpolation range
    std::ofstream profile(fPrefix + "-profile.txt");
    profile << std::setprecision(10) << "# y" << (HasTarget() ? "" : " K_reference") << " K_initial K_adjusted" << std::endl;
    const TVarK initial = MakeFunction(fTheta0);
    const int nsample = 200;
    const REAL y0 = HasTarget() ? fSettings.fYMin : std::min(fSettings.fYMin, fRefFunction.fY.front());
    const REAL y1 = HasTarget() ? fSettings.fYMax : std::max(fSettings.fYMax, fRefFunction.fY.back());
    for (int s = 0; s <= nsample; s++) {
      TPZManVector<REAL, 3> x = {0.0, y0 + (y1 - y0) * REAL(s) / REAL(nsample), 0.0};
      profile << x[1] << " ";
      if (!HasTarget()) profile << fRefFunction.Evaluate(x) << " ";
      profile << initial.Evaluate(x) << " " << fSimData.fTReservoirProperties.fVariablePermeability.Evaluate(x) << std::endl;
    }
  }

  std::vector<std::pair<std::string, std::vector<REAL>>> fields;
  if (HasTarget()) {
    const std::vector<REAL> target = Dye(fReference), obtained = Dye(fCurrent);
    std::vector<REAL> diff(target.size());
    REAL targetVolume = 0.0, obtainedVolume = 0.0;
    for (size_t i = 0; i < diff.size(); i++) {
      diff[i] = obtained[i] - target[i];
      targetVolume += fReference.fVolume[i] * target[i];
      obtainedVolume += fReference.fVolume[i] * obtained[i];
    }
    std::cout << "Dye volume in the module (without porosity): target " << targetVolume << " m^3, obtained "
              << obtainedVolume << " m^3" << std::endl;
    fields = {{"DyeTarget", target},
              {"DyeObtained", obtained},
              {"DyeDifference", diff},
              {"DyeInitialGuess", Dye(fInitialGuess)},
              {"PermeabilityAdjusted", fCurrent.fKappa},
              {"PermeabilityInitialGuess", fInitialGuess.fKappa}};
  } else {
    std::vector<REAL> diff(fReference.fSaturation.size());
    for (size_t i = 0; i < diff.size(); i++) diff[i] = fCurrent.fSaturation[i] - fReference.fSaturation[i];
    fields = {{"SaturationReference", fReference.fSaturation},
              {"SaturationAdjusted", fCurrent.fSaturation},
              {"SaturationDifference", diff},
              {"SaturationInitialGuess", fInitialGuess.fSaturation},
              {"PermeabilityReference", fReference.fKappa},
              {"PermeabilityAdjusted", fCurrent.fKappa},
              {"PermeabilityInitialGuess", fInitialGuess.fKappa}};
  }
  TPZGeoMesh *gmesh = ReadMeshFromGmsh(fSimData);
  WriteCellVTK(fPrefix + "-result.vtk", gmesh, fReference.fGeoIndex, fields);
  delete gmesh;
  std::cout << "Wrote " << fPrefix << "-result.vtk, " << fPrefix << "-history.txt and " << fPrefix << "-profile.txt" << std::endl;
}
