// AdjustPermeability
//
// Recovers the coefficients of the permeability function from a reference saturation field.
//
//  1. Run the configuration of the .json input with the permeability given in the "Domains" block
//     ("KBottom"/"KTop" of every domain with "VariableK": true) and keep the final saturation as reference.
//  2. Starting again from the uniform initial saturation, run the simulation with a trial set of coefficients
//     (block "PermeabilityAdjustment" of the .json file).
//  3. Error norm: E = sum_i V_i (S_i - Sref_i)^2 / sum_i V_i  (volume weighted, normalised by the total volume).
//  4. Derivatives of the saturations (and therefore of E) with respect to the coefficients by forward differences.
//     Coefficients listed in "FixedCoefficients" (e.g. ["KBottom"]) keep their initial value.
//  5./6. Gauss-Newton (Levenberg-Marquardt damped) updates of the coefficients with a backtracking line search,
//     until the norm of dE/dtheta drops below "GradientTolerance".
//     The unknowns are theta = ln(K), which keeps K positive and puts all coefficients on the same scale.
//  7. Post-processing: AdjustPermeability-result.vtk with the reference, adjusted and difference saturations
//     (and the reference/adjusted permeabilities), plus AdjustPermeability-history.txt.
//
// Usage: AdjustPermeability [input.json]   (default AdjustPermeability.json, read from INPUTDIR)

#include "TPZGmshReader.h"
#include "TPZMultiphysicsCompMesh.h"
#include "TSFApproxCreator.h"
#include "TSFProblemData.h"
#include "TSFSFIAnalysis.h"
#include "pzgeoel.h"
#include "pzgmesh.h"
#include "pzlog.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

using json = nlohmann::json;

namespace {

/// One coefficient of the permeability function: KBottom or KTop of a variable-permeability domain
struct TCoefficient {
  int fMatId;
  bool fIsTop;
  std::string Name() const { return "matid " + std::to_string(fMatId) + (fIsTop ? " KTop" : " KBottom"); }
};

/// Settings of the adjustment, from the "PermeabilityAdjustment" block of the input file
struct TAdjustSettings {
  std::vector<REAL> fInitialK;  // initial guess, one value per coefficient
  std::vector<bool> fFixed;     // coefficients kept at their initial value
  int fMaxIterations = 20;
  REAL fGradientTolerance = 1.0e-8; // on ||dE/dtheta||, theta = ln K
  REAL fErrorTolerance = 1.0e-14;   // stop as well when E itself is this small
  REAL fFDPerturbation = 1.0e-2;    // forward-difference step in ln K (1%)
  REAL fMaxLogStep = 1.0;           // largest change of ln K in one update
  int fMaxLineSearch = 6;
  REAL fEigenCutoff = 1.0e-3;       // eigenvalues of J^T J below cutoff * largest are treated as zero
};

/// Saturation field (and what is needed to weigh and plot it) at the end of a forward run
struct TForwardResult {
  std::vector<REAL> fSaturation;
  std::vector<REAL> fVolume;
  std::vector<REAL> fKappa;
  std::vector<int64_t> fGeoIndex;
};

TPZGeoMesh *ReadMeshFromGmsh(TSFProblemData &simData) {
  TPZGeoMesh *gmesh = new TPZGeoMesh();
  std::string file_name = std::string(INPUTDIR) + "/" + simData.fTGeometry.fGmshFile;
  TPZGmshReader reader;
  reader.GeometricGmshMesh(file_name, gmesh);
  return gmesh;
}

std::vector<TCoefficient> CollectCoefficients(TSFProblemData &simData) {
  std::vector<TCoefficient> coefs;
  for (auto &it : simData.fTReservoirProperties.fVariablePermeability) {
    if (!it.second.fIsVariable) continue;
    coefs.push_back({it.first, false});
    coefs.push_back({it.first, true});
  }
  return coefs;
}

std::vector<REAL> GetPermeability(TSFProblemData &simData, const std::vector<TCoefficient> &coefs) {
  std::vector<REAL> K(coefs.size());
  for (size_t j = 0; j < coefs.size(); j++) {
    auto &varK = simData.fTReservoirProperties.fVariablePermeability[coefs[j].fMatId];
    K[j] = coefs[j].fIsTop ? varK.fKTop : varK.fKBottom;
  }
  return K;
}

void SetPermeability(TSFProblemData &simData, const std::vector<TCoefficient> &coefs, const std::vector<REAL> &K) {
  for (size_t j = 0; j < coefs.size(); j++) {
    auto &varK = simData.fTReservoirProperties.fVariablePermeability[coefs[j].fMatId];
    (coefs[j].fIsTop ? varK.fKTop : varK.fKBottom) = K[j];
  }
}

TAdjustSettings ReadAdjustSettings(const std::string &filename, TSFProblemData &simData, const std::vector<TCoefficient> &coefs) {
  TAdjustSettings settings;
  // default initial guess: the constant "K" of the domain for both coefficients
  for (auto &c : coefs) settings.fInitialK.push_back(simData.fTReservoirProperties.fPorosityAndPermeability[c.fMatId].second);

  std::ifstream file(std::string(INPUTDIR) + "/" + filename);
  json input = json::parse(file, nullptr, true, true);
  settings.fFixed.assign(coefs.size(), false);
  if (input.find("PermeabilityAdjustment") == input.end()) return settings;
  auto &adj = input["PermeabilityAdjustment"];

  if (adj.contains("InitialKBottom") || adj.contains("InitialKTop")) {
    for (size_t j = 0; j < coefs.size(); j++) {
      const char *key = coefs[j].fIsTop ? "InitialKTop" : "InitialKBottom";
      if (adj.contains(key)) settings.fInitialK[j] = adj[key].get<REAL>();
    }
  }
  if (adj.contains("MaxIterations")) settings.fMaxIterations = adj["MaxIterations"];
  if (adj.contains("GradientTolerance")) settings.fGradientTolerance = adj["GradientTolerance"];
  if (adj.contains("ErrorTolerance")) settings.fErrorTolerance = adj["ErrorTolerance"];
  if (adj.contains("FDPerturbation")) settings.fFDPerturbation = adj["FDPerturbation"];
  if (adj.contains("MaxLogStep")) settings.fMaxLogStep = adj["MaxLogStep"];
  if (adj.contains("MaxLineSearch")) settings.fMaxLineSearch = adj["MaxLineSearch"];
  if (adj.contains("EigenCutoff")) settings.fEigenCutoff = adj["EigenCutoff"];
  // "FixedCoefficients": ["KBottom"] fixes KBottom of every variable domain; "matid 1 KTop" fixes a single one
  if (adj.contains("FixedCoefficients")) {
    for (auto &entry : adj["FixedCoefficients"]) {
      const std::string name = entry.get<std::string>();
      bool found = false;
      for (size_t j = 0; j < coefs.size(); j++) {
        const std::string kind = coefs[j].fIsTop ? "KTop" : "KBottom";
        if (name == kind || name == coefs[j].Name()) {
          settings.fFixed[j] = true;
          found = true;
        }
      }
      if (!found) {
        std::cerr << "AdjustPermeability: unknown entry \"" << name << "\" in FixedCoefficients" << std::endl;
        DebugStop();
      }
    }
  }
  return settings;
}

/// Run the full simulation from the uniform initial saturation with the permeability currently stored in simData
TForwardResult RunForward(TSFProblemData &simData, const std::string &label) {
  std::cout << "  forward run [" << label << "]" << std::flush;
  TPZGeoMesh *gmesh = ReadMeshFromGmsh(simData);

  TSFApproxCreator approxCreator(gmesh);
  approxCreator.SetProblemData(&simData);
  approxCreator.ConfigureDarcySpace();
  approxCreator.AddDarcyMaterials();
  TPZMultiphysicsCompMesh *darcy_cmesh = approxCreator.CreateApproximationSpace();
  approxCreator.BuildTransportCmesh();
  TPZCompMesh *transport_cmesh = approxCreator.GetTransportCmesh();

  TForwardResult result;
  {
    TSFSFIAnalysis sfi(darcy_cmesh, transport_cmesh);
    sfi.SetProblemData(&simData);
    sfi.Initialize(); // sets the uniform initial saturation

    std::ofstream log("AdjustPermeability-forward.log");
    const int nsteps = simData.fTNumerics.fNSteps;
    const REAL dt = simData.fTNumerics.fDt;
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

void PrintCoefficients(std::ostream &out, const std::vector<TCoefficient> &coefs, const std::vector<REAL> &K) {
  for (size_t j = 0; j < coefs.size(); j++) out << "    " << coefs[j].Name() << " = " << K[j] << std::endl;
}

} // namespace

int main(int argc, char *const argv[]) {
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG(std::string(INPUTDIR) + "/subFlow-log.cfg");
#endif

  const std::string inputFile = argc > 1 ? argv[1] : "AdjustPermeability.json";
  TSFProblemData simData;
  simData.ReadJSONFile(inputFile);

  const std::vector<TCoefficient> coefs = CollectCoefficients(simData);
  if (coefs.empty()) {
    std::cerr << "AdjustPermeability: no domain with \"VariableK\": true in " << inputFile << std::endl;
    return 1;
  }
  const int ncoef = static_cast<int>(coefs.size());
  const TAdjustSettings settings = ReadAdjustSettings(inputFile, simData, coefs);
  std::cout << std::setprecision(8);

  // coefficients that are adjusted (the others stay at their initial value)
  std::vector<int> active;
  for (int j = 0; j < ncoef; j++)
    if (!settings.fFixed[j]) active.push_back(j);
  const int nact = static_cast<int>(active.size());
  if (nact == 0) {
    std::cerr << "AdjustPermeability: all coefficients are fixed, nothing to adjust" << std::endl;
    return 1;
  }
  for (int j = 0; j < ncoef; j++)
    if (settings.fFixed[j]) std::cout << "Kept fixed: " << coefs[j].Name() << " = " << settings.fInitialK[j] << std::endl;

  // ---- Step 1: reference run with the permeability given in the input file
  const std::vector<REAL> Kref = GetPermeability(simData, coefs);
  std::cout << "Step 1: reference simulation with" << std::endl;
  PrintCoefficients(std::cout, coefs, Kref);
  const TForwardResult reference = RunForward(simData, "reference");

  // ---- Step 2: restart from the uniform initial saturation with the initial guess
  std::vector<REAL> theta(ncoef);
  for (int j = 0; j < ncoef; j++) theta[j] = std::log(settings.fInitialK[j]);
  auto ToK = [](const std::vector<REAL> &th) {
    std::vector<REAL> K(th.size());
    for (size_t j = 0; j < th.size(); j++) K[j] = std::exp(th[j]);
    return K;
  };
  auto Evaluate = [&](const std::vector<REAL> &th, const std::string &label) {
    SetPermeability(simData, coefs, ToK(th));
    return RunForward(simData, label);
  };

  std::cout << "Step 2: simulation with the initial guess" << std::endl;
  PrintCoefficients(std::cout, coefs, ToK(theta));
  TForwardResult current = Evaluate(theta, "initial guess");
  const TForwardResult initialGuess = current;
  std::vector<REAL> r = Residual(current, reference);
  REAL E = ErrorNorm(r);

  std::ofstream history("AdjustPermeability-history.txt");
  history << std::setprecision(10) << "# iteration error gradient_norm";
  for (auto &c : coefs) history << " \"" << c.Name() << "\"";
  history << std::endl;
  auto WriteHistory = [&](int it, REAL err, REAL gnorm) {
    history << it << " " << err << " " << gnorm;
    for (REAL k : ToK(theta)) history << " " << k;
    history << std::endl;
  };

  // ---- Steps 3-6: Gauss-Newton iterations on theta = ln K
  bool converged = false;
  REAL mu = 1.0e-8; // Levenberg-Marquardt damping, relative to the diagonal of J^T J
  for (int iter = 0; iter <= settings.fMaxIterations; iter++) {
    std::cout << "\nIteration " << iter << ": error = " << E << std::endl;
    if (E <= settings.fErrorTolerance) {
      WriteHistory(iter, E, 0.0);
      std::cout << "Error below tolerance " << settings.fErrorTolerance << std::endl;
      converged = true;
      break;
    }

    // Step 4: Jacobian of the weighted residual by forward differences, J[i][j] = dr_i/dtheta_j
    const size_t ncell = r.size();
    std::vector<std::vector<REAL>> J(ncell, std::vector<REAL>(nact, 0.0));
    for (int a = 0; a < nact; a++) {
      const int j = active[a];
      std::vector<REAL> thp = theta;
      thp[j] += settings.fFDPerturbation;
      const std::vector<REAL> rp = Residual(Evaluate(thp, "d/d " + coefs[j].Name()), reference);
      for (size_t i = 0; i < ncell; i++) J[i][a] = (rp[i] - r[i]) / settings.fFDPerturbation;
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
    for (int a = 0; a < nact; a++) std::cout << "  dE/d ln(" << coefs[active[a]].Name() << ") = " << 2.0 * JTr[a];
    std::cout << std::endl;
    WriteHistory(iter, E, gnorm);

    if (gnorm < settings.fGradientTolerance) {
      std::cout << "Gradient below tolerance " << settings.fGradientTolerance << std::endl;
      converged = true;
      break;
    }
    if (iter == settings.fMaxIterations) break;

    // Step 5/6: Gauss-Newton step dtheta = -(J^T J)^+ J^T r, with a truncated eigen-decomposition so that
    // combinations of coefficients the saturation does not depend on are left unchanged, plus
    // Levenberg-Marquardt damping (mu) and a backtracking line search.
    std::vector<REAL> lambda;
    std::vector<std::vector<REAL>> V;
    SymmetricEigen(JTJ, lambda, V);
    const REAL lmax = *std::max_element(lambda.begin(), lambda.end());
    for (int k = 0; k < nact && nact > 1; k++) {
      const bool dropped = lambda[k] <= settings.fEigenCutoff * lmax;
      std::cout << "  eigen-direction ";
      for (int a = 0; a < nact; a++) std::cout << (a ? " + " : "") << V[a][k] << " ln(" << coefs[active[a]].Name() << ")";
      std::cout << "  eigenvalue ratio " << lambda[k] / lmax << (dropped ? "  -> not identifiable, kept fixed" : "") << std::endl;
    }
    bool accepted = false;
    for (int attempt = 0; attempt < 4 && !accepted; attempt++) {
      std::vector<REAL> dtheta(ncoef, 0.0); // full length, zero for the fixed coefficients
      for (int k = 0; k < nact; k++) {
        if (lambda[k] <= settings.fEigenCutoff * lmax) continue;
        REAL proj = 0.0;
        for (int a = 0; a < nact; a++) proj += V[a][k] * JTr[a];
        const REAL coef = -proj / (lambda[k] + mu * lmax);
        for (int a = 0; a < nact; a++) dtheta[active[a]] += coef * V[a][k];
      }
      REAL maxstep = 0.0;
      for (REAL d : dtheta) maxstep = std::max(maxstep, std::fabs(d));
      if (maxstep == 0.0) break;
      if (maxstep > settings.fMaxLogStep)
        for (REAL &d : dtheta) d *= settings.fMaxLogStep / maxstep;

      REAL alpha = 1.0;
      for (int ls = 0; ls < settings.fMaxLineSearch; ls++, alpha *= 0.5) {
        std::vector<REAL> thnew(ncoef);
        for (int a = 0; a < ncoef; a++) thnew[a] = theta[a] + alpha * dtheta[a];
        TForwardResult trial = Evaluate(thnew, "update, step " + std::to_string(alpha));
        std::vector<REAL> rnew = Residual(trial, reference);
        const REAL Enew = ErrorNorm(rnew);
        std::cout << "  step " << alpha << ": error " << Enew << std::endl;
        if (Enew < E) {
          theta = thnew;
          current = std::move(trial);
          r = std::move(rnew);
          E = Enew;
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
    std::cout << "  updated coefficients:" << std::endl;
    PrintCoefficients(std::cout, coefs, ToK(theta));
  }

  const std::vector<REAL> Kadj = ToK(theta);
  SetPermeability(simData, coefs, Kadj);
  std::cout << "\n" << (converged ? "Converged" : "Not converged") << ", final error " << E << std::endl;
  std::cout << "Reference vs adjusted coefficients:" << std::endl;
  for (int j = 0; j < ncoef; j++)
    std::cout << "    " << coefs[j].Name() << ": reference " << Kref[j] << "  adjusted " << Kadj[j]
              << "  relative difference " << (Kadj[j] - Kref[j]) / Kref[j] << std::endl;

  // ---- Step 7: post-processing
  std::vector<REAL> diff(reference.fSaturation.size());
  for (size_t i = 0; i < diff.size(); i++) diff[i] = current.fSaturation[i] - reference.fSaturation[i];
  TPZGeoMesh *gmesh = ReadMeshFromGmsh(simData);
  WriteCellVTK("AdjustPermeability-result.vtk", gmesh, reference.fGeoIndex,
               {{"SaturationReference", reference.fSaturation},
                {"SaturationAdjusted", current.fSaturation},
                {"SaturationDifference", diff},
                {"SaturationInitialGuess", initialGuess.fSaturation},
                {"PermeabilityReference", reference.fKappa},
                {"PermeabilityAdjusted", current.fKappa}});
  delete gmesh;
  std::cout << "Wrote AdjustPermeability-result.vtk and AdjustPermeability-history.txt" << std::endl;

  return converged ? 0 : 2;
}
