#include "TSFMatFlowrateInterface.h"

TSFMatFlowrateInterface::TSFMatFlowrateInterface() : TPZRegisterClassId(&TSFMatFlowrateInterface::ClassId), TBase(), fDimension(0), fFlowrate(0.0), fBoundaryMeasure(0.0) {}

TSFMatFlowrateInterface::TSFMatFlowrateInterface(int matid, int dimension) : TPZRegisterClassId(&TSFMatFlowrateInterface::ClassId), TBase(matid), fDimension(dimension), fFlowrate(0.0), fBoundaryMeasure(0.0) {}

[[nodiscard]] int TSFMatFlowrateInterface::ClassId() const {
  return Hash("TSFMatFlowrateInterface") ^ TBase::ClassId();
}

void TSFMatFlowrateInterface::ContributeInterface(const TPZMaterialDataT<STATE> &data, const std::map<int, TPZMaterialDataT<STATE>> &dataleft, const std::map<int, TPZMaterialDataT<STATE>> &dataright, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) {
  // Weak imposition of the flowrate Q through the boundary, with the constant boundary pressure P as Lagrange multiplier:
  //   flux equation:     ... + int(P v.n) = ...      -> ek(u, P) = g
  //   flowrate equation: int(u.n) = Q                -> ek(P, u) = g^T, ef(P) = Q
  // where g_i = int(phi_i . n). Q is distributed among the interface elements by weight / |Gamma|, so that the
  // contributions of all the interfaces sum up to Q.
  // The left element is the boundary element (normal flux, mesh 0) and the right element is the constant pressure.
  // The flux variable is already integrated along the circumference in the axisymmetric case, so no 2*pi*r is needed.
  if (fBoundaryMeasure <= 0.0) DebugStop();

  const TPZFMatrix<REAL> &phiU = dataleft.at(0).phi; // normal flux shape functions (phi . n)
  const int nPhiU = phiU.Rows();
  const int pIndex = nPhiU; // the single equation of the constant pressure comes after the fluxes
  if (ek.Rows() != nPhiU + 1) DebugStop();

  TPZFNMatrix<1, REAL> Aux(1, 1, 1.);

  ek.AddContribution(0, pIndex, phiU, 0, Aux, 0, weight); // g
  ek.AddContribution(pIndex, 0, Aux, 0, phiU, 1, weight); // g^T
  ef(pIndex, 0) += fFlowrate * weight / fBoundaryMeasure;

  // Residual vector (negative): ef = f - ek * x. It is always needed, since the Newton iterations solve for the
  // correction and this element is never condensed (TPZFastCondensedElement only computes it for condensed elements)
  const STATE normalFlux = dataleft.at(0).sol[0][0];
  const STATE pressure = dataright.rbegin()->second.sol[0][0];
  ef.AddContribution(0, 0, phiU, 0, Aux, 0, -pressure * weight);
  ef(pIndex, 0) += -normalFlux * weight;
}

void TSFMatFlowrateInterface::FillDataRequirementsInterface(TPZMaterialDataT<STATE> &data, std::map<int, TPZMaterialDataT<STATE>> &datavec_left, std::map<int, TPZMaterialDataT<STATE>> &datavec_right) {
  data.SetAllRequirements(false);
  for (auto &it : datavec_left) {
    it.second.SetAllRequirements(false);
    it.second.fNeedsSol = true;
  }
  for (auto &it : datavec_right) {
    it.second.SetAllRequirements(false);
    it.second.fNeedsSol = true;
  }
}
