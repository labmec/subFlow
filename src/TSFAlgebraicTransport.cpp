//
//  Created by Giovane Avancini on 10/01/26.
//  Copied from iMRS and is evolving to fit subFlow needs
//  PLEASE ADAPT THIS FILE
//

#include "TSFAlgebraicTransport.h"
#include <algorithm>

/// Default constructor
TSFAlgebraicTransport::TSFAlgebraicTransport() {}

/// Copy constructor
TSFAlgebraicTransport::TSFAlgebraicTransport(const TSFAlgebraicTransport &other) {
  fboundaryCMatVal = other.fboundaryCMatVal;
  fNFluxCoefficients = other.fNFluxCoefficients;
  fWaterMassOut = other.fWaterMassOut;
  fWaterMassIn = other.fWaterMassIn;
  fWaterMass = other.fWaterMass;
  fGasMassOut = other.fGasMassOut;
  fGasMassIn = other.fGasMassIn;
  fGasMass = other.fGasMass;
  fInitialWaterMass = other.fInitialWaterMass;
  fInitialGasMass = other.fInitialGasMass;
  fNVolumesTransport = other.fNVolumesTransport;
  fCellsData = other.fCellsData;
  fInterfaceData = other.fInterfaceData;
}

/// Assignment operator
const TSFAlgebraicTransport &TSFAlgebraicTransport::operator=(const TSFAlgebraicTransport &other) {
  if (this == &other) return *this;
  fboundaryCMatVal = other.fboundaryCMatVal;
  fNFluxCoefficients = other.fNFluxCoefficients;
  fWaterMassOut = other.fWaterMassOut;
  fWaterMassIn = other.fWaterMassIn;
  fWaterMass = other.fWaterMass;
  fGasMassOut = other.fGasMassOut;
  fGasMassIn = other.fGasMassIn;
  fGasMass = other.fGasMass;
  fInitialWaterMass = other.fInitialWaterMass;
  fInitialGasMass = other.fInitialGasMass;
  fNVolumesTransport = other.fNVolumesTransport;
  fCellsData = other.fCellsData;
  fInterfaceData = other.fInterfaceData;
  return *this;
}

/// Default destructor
TSFAlgebraicTransport::~TSFAlgebraicTransport() {}

void TSFAlgebraicTransport::TCellData::SetProblemData(TSFProblemData *simData) {
  fSimData = simData;
}

namespace {
// Prints v[i] if it exists, otherwise a placeholder, so Print never reads out of bounds
// Harmonic average used for the permeability at an interface between two cells
REAL HarmonicAverage(REAL kL, REAL kR) {
  const REAL sum = kL + kR;
  if (sum <= 0.0) return 0.0;
  return 2.0 * kL * kR / sum;
}

template <class T>
void PrintEntry(std::ostream &out, const std::vector<T> &v, size_t i) {
  if (i < v.size())
    out << v[i];
  else
    out << "n/a";
}
} // namespace

// TInterfaceData Methods
void TSFAlgebraicTransport::TInterfaceData::Print(std::ostream &out) const {

  const size_t ninterfaces = this->fFluxSign.size();
  out << "Material_ID: " << this->fMatid << std::endl;
  out << "Number of interfaces: " << ninterfaces << std::endl;
  for (size_t iinter = 0; iinter < ninterfaces; iinter++) {
    out << "Interface: " << iinter << std::endl;
    out << "CelIndex: ";
    PrintEntry(out, fcelindex, iinter);
    out << std::endl;
    if (iinter < fLeftRightVolIndex.size()) {
      out << "Left_Index: " << this->fLeftRightVolIndex[iinter].first << std::endl;
      out << "Right_Index: " << this->fLeftRightVolIndex[iinter].second << std::endl;
    }
    if (iinter < fLeftRightGelIndex.size()) {
      out << "Left_GelIndex: " << this->fLeftRightGelIndex[iinter].first << std::endl;
      out << "Right_GelIndex: " << this->fLeftRightGelIndex[iinter].second << std::endl;
    }
    out << "fCoefficientsFlux: ";
    for (size_t icoe = 0; icoe < fCoefficientsFlux.size(); icoe++) {
      PrintEntry(out, fCoefficientsFlux[icoe], iinter);
      out << " ";
    }
    out << std::endl;
    out << "IntegralFluxFunctions: ";
    PrintEntry(out, fIntegralFluxFunctions, iinter);
    out << std::endl;
    out << "IntegralFlux: ";
    PrintEntry(out, fIntegralFlux, iinter);
    out << std::endl;
    out << "fFluxSign: " << fFluxSign[iinter] << std::endl;
    out << "fNormalDirection: ";
    if (iinter < fNormalFaceDirection.size()) {
      out << std::get<0>(fNormalFaceDirection[iinter]) << " ";
      out << std::get<1>(fNormalFaceDirection[iinter]) << " ";
      out << std::get<2>(fNormalFaceDirection[iinter]) << " ";
    } else {
      out << "n/a";
    }
    out << std::endl;
    out << "Area: ";
    PrintEntry(out, fArea, iinter);
    out << std::endl
        << std::endl;
  }
}

// TCellData Methods
void TSFAlgebraicTransport::TCellData::UpdateSaturations(TPZFMatrix<STATE> &sol) {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    int eq_number = fEqNumber[icell];
    fSaturation[icell] = sol(eq_number);
  }
}

void TSFAlgebraicTransport::TCellData::SetLastStateSaturation() {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    int eq_number = fEqNumber[icell];
    fSaturationLastState[icell] = fSaturation[icell];
  }
}

void TSFAlgebraicTransport::TCellData::UpdateSaturationsTo(TPZFMatrix<STATE> &sol) {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    int eq_number = fEqNumber[icell];
    sol(eq_number) = fSaturation[icell];
  }
}

void TSFAlgebraicTransport::TCellData::UpdateFractionalFlowsAndLambda(int krModel) {
  auto lambdaWfunc = fSimData->fTPetroPhysics.fLambdaw[krModel];
  auto lambdaGfunc = fSimData->fTPetroPhysics.fLambdag[krModel];
  auto lambdaTotalfunc = fSimData->fTPetroPhysics.fLambdaTotal[krModel];
  auto fwfunc = fSimData->fTPetroPhysics.fFw[krModel];
  auto fgfunc = fSimData->fTPetroPhysics.fFg[krModel];

  int nvols = this->fVolume.size();
  for (int ivol = 0; ivol < nvols; ivol++) {

    REAL sw = this->fSaturation[ivol];
    REAL bw = this->fVolumeFactorWater[ivol];
    REAL bg = this->fVolumeFactorGas[ivol];
    auto fwfvalderiv = fwfunc(sw, bw, bg);
    auto fgvalderiv = fgfunc(sw, bw, bg);
    auto lambdaWvalderiv = lambdaWfunc(sw, bw);
    auto lambdaGvalderiv = lambdaGfunc(sw, bg);
    auto lambdaTotalvalderiv = lambdaTotalfunc(sw, bw, bg);
    this->fWaterfractionalflow[ivol] = std::get<0>(fwfvalderiv);
    this->fDerivativeWfractionalflow[ivol] = std::get<1>(fwfvalderiv);
    this->fGasfractionalflow[ivol] = std::get<0>(fgvalderiv);
    this->fDerivativeGfractionalflow[ivol] = std::get<1>(fgvalderiv);
    this->fLambda[ivol] = std::get<0>(lambdaTotalvalderiv);
    this->fDlambdaWaterdsw[ivol] = std::get<1>(lambdaWvalderiv);
    this->fDlambdaGasdsw[ivol] = std::get<1>(lambdaGvalderiv);
  }
}

void TSFAlgebraicTransport::TCellData::UpdateDensitiesAndVolumeFactor() {
  int ncells = fVolume.size();
  auto WaterDensityFunc = fSimData->fTFluidProperties.fWaterDensityFunc;
  auto GasDensityFunc = fSimData->fTFluidProperties.fGasDensityFunc;

  if (WaterDensityFunc) {
    for (int icell = 0; icell < ncells; icell++) {
      REAL pressure = fPressure[icell];
      auto densityWvalderiv = WaterDensityFunc(pressure);
      auto densityGvalderiv = GasDensityFunc(pressure);
#ifdef PZDEBUG
      if (std::get<0>(densityWvalderiv) < 0.0 || std::get<0>(densityGvalderiv) < 0.0)
        std::cout << "Negative density value detected! " << std::endl;
#endif
      fDensityWater[icell] = std::get<0>(densityWvalderiv);
      fDdensityWaterdp[icell] = std::get<1>(densityWvalderiv);
      fDensityGas[icell] = std::get<0>(densityGvalderiv);
      fDdensityGasdp[icell] = std::get<1>(densityGvalderiv);
      fVolumeFactorWater[icell] = fReferenceDensity[0] / fDensityWater[icell];
      fVolumeFactorGas[icell] = fReferenceDensity[1] / fDensityGas[icell];
    }
  }
}

void TSFAlgebraicTransport::TCellData::SetLastStateDensities() {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    fDensityWaterLastState[icell] = fDensityWater[icell];
    fDensityGasLastState[icell] = fDensityGas[icell];
  }
}

void TSFAlgebraicTransport::TCellData::UpdateMixedDensity() {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    REAL mixedDen = (fWaterfractionalflow[icell] * fDensityWater[icell]) + fGasfractionalflow[icell] * fDensityGas[icell];
    fMixedDensity[icell] = mixedDen;
  }
}

void TSFAlgebraicTransport::TCellData::SetLastStateVolumeFactor() {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    fVolumeFactorGasLastState[icell] = fVolumeFactorGas[icell];
    fVolumeFactorWaterLastState[icell] = fVolumeFactorWater[icell];
  }
}

void TSFAlgebraicTransport::TCellData::SetLastStateVariables() {
  int ncells = fVolume.size();
  for (int icell = 0; icell < ncells; icell++) {
    fSaturationLastState[icell] = fSaturation[icell];
    fDensityWaterLastState[icell] = fDensityWater[icell];
    fDensityGasLastState[icell] = fDensityGas[icell];
    fVolumeFactorGasLastState[icell] = fVolumeFactorGas[icell];
    fVolumeFactorWaterLastState[icell] = fVolumeFactorWater[icell];
  }
}

void TSFAlgebraicTransport::TCellData::Print(std::ostream &out) const {
  // Fluid properties, shared by all cells ([0] = water, [1] = gas)
  out << "Water compressibility: ";
  PrintEntry(out, fCompressibility, 0);
  out << std::endl;
  out << "Gas compressibility: ";
  PrintEntry(out, fCompressibility, 1);
  out << std::endl;
  out << "Water viscosity: ";
  PrintEntry(out, fViscosity, 0);
  out << std::endl;
  out << "Gas viscosity: ";
  PrintEntry(out, fViscosity, 1);
  out << std::endl;
  out << "Reference Water density: ";
  PrintEntry(out, fReferenceDensity, 0);
  out << std::endl;
  out << "Reference Gas density: ";
  PrintEntry(out, fReferenceDensity, 1);
  out << std::endl;

  const size_t nels = this->fVolume.size();
  out << "Number of cells: " << nels << std::endl;
  auto line = [&out](const char *label, const std::vector<REAL> &v, size_t i) {
    out << label << ": ";
    PrintEntry(out, v, i);
    out << std::endl;
  };
  for (size_t iel = 0; iel < nels; iel++) {
    out << "Cell: " << iel << std::endl;
    line("EqNumber", fEqNumber, iel);
    line("Volume", fVolume, iel);
    line("MatId", fMatId, iel);
    line("GeoIndex", fGeoIndex, iel);
    line("Pressure", fPressure, iel);
    line("Saturation", fSaturation, iel);
    line("Saturation Last State", fSaturationLastState, iel);
    line("Water density", fDensityWater, iel);
    line("Water density derivative", fDdensityWaterdp, iel);
    line("Water density Last State", fDensityWaterLastState, iel);
    line("Volume Factor Water", fVolumeFactorWater, iel);
    line("Volume Factor Water Last State", fVolumeFactorWaterLastState, iel);
    line("Gas density", fDensityGas, iel);
    line("Gas density derivative", fDdensityGasdp, iel);
    line("Gas density Last State", fDensityGasLastState, iel);
    line("Volume Factor Gas", fVolumeFactorGas, iel);
    line("Volume Factor Gas Last State", fVolumeFactorGasLastState, iel);
    line("Mixed Density", fMixedDensity, iel);
    line("Lambda", fLambda, iel);
    line("Water Lambda derivative", fDlambdaWaterdsw, iel);
    line("Gas Lambda derivative", fDlambdaGasdsw, iel);
    line("Porosity", fPorosity, iel);
    line("Permeability", fKappa, iel);
    line("Water Fractional Flow", fWaterfractionalflow, iel);
    line("Water Fractional Flow Derivative", fDerivativeWfractionalflow, iel);
    line("Gas Fractional Flow", fGasfractionalflow, iel);
    line("Gas Fractional Flow Derivative", fDerivativeGfractionalflow, iel);
    out << "Center Cord: ";
    if (iel < fCenterCoordinate.size()) {
      for (size_t ic = 0; ic < fCenterCoordinate[iel].size(); ic++) {
        out << fCenterCoordinate[iel][ic] << " ";
      }
    }
    out << std::endl
        << std::endl;
  }
}

// TSFAlgebraicTransport Methods
void TSFAlgebraicTransport::Print(std::ostream &out) const {
  out << "=========== TSFAlgebraicTransport ===========" << std::endl;
  out << "Number of transport volumes: " << fNVolumesTransport << std::endl;
  out << "Number of flux coefficients: " << fNFluxCoefficients << std::endl;

  out << "Boundary conditions (matid -> type, value):" << std::endl;
  for (const auto &bc : fboundaryCMatVal) {
    out << "  " << bc.first << " -> " << bc.second.first << ", " << bc.second.second << std::endl;
  }

  out << "Mass bookkeeping:" << std::endl;
  out << "  Initial water mass: " << fInitialWaterMass << std::endl;
  out << "  Water mass: " << fWaterMass << std::endl;
  out << "  Water mass in: " << fWaterMassIn << std::endl;
  out << "  Water mass out: " << fWaterMassOut << std::endl;
  out << "  Initial gas mass: " << fInitialGasMass << std::endl;
  out << "  Gas mass: " << fGasMass << std::endl;
  out << "  Gas mass in: " << fGasMassIn << std::endl;
  out << "  Gas mass out: " << fGasMassOut << std::endl;

  out << "----------- Cells data -----------" << std::endl;
  fCellsData.Print(out);

  out << "----------- Interface data (" << fInterfaceData.size() << " materials) -----------" << std::endl;
  for (const auto &interface : fInterfaceData) {
    out << "Interface material key: " << interface.first << std::endl;
    interface.second.Print(out);
  }
  out << "=============================================" << std::endl;
}

void TSFAlgebraicTransport::ComputeMassBalance(REAL dt) {
  // 1) Mass of each phase currently stored in the cells: phi * V * S * rho
  fWaterMass = 0.0;
  fGasMass = 0.0;
  const int64_t ncells = fCellsData.fVolume.size();
  for (int64_t icell = 0; icell < ncells; icell++) {
    const REAL phi = fCellsData.fPorosity[icell];
    const REAL V = fCellsData.fVolume[icell];
    const REAL Sw = fCellsData.fSaturation[icell];
    const REAL Sg = 1.0 - Sw;
    fWaterMass += phi * V * Sw * fCellsData.fDensityWater[icell];
    fGasMass += phi * V * Sg * fCellsData.fDensityGas[icell];
  }

  // 2) Mass that crossed the boundaries during this time step.
  // The integrated flux F is a volumetric flux at reference conditions (the volume factors are embedded in the
  // mobilities), positive when leaving the domain. The mass flux of each phase is therefore rho_ref * f_phase * F.
  // The inlet/outlet logic mirrors ContributeBC, so that the bookkeeping matches what the transport problem solved.
  const REAL rhowRef = fCellsData.fReferenceDensity[0];
  const REAL rhogRef = fCellsData.fReferenceDensity[1];
  const REAL zerotol = 1.e-10;
  const int krmodel = fCellsData.fSimData->fTPetroPhysics.fKrModel;
  auto fwfunc = fCellsData.fSimData->fTPetroPhysics.fFw[krmodel];
  auto fgfunc = fCellsData.fSimData->fTPetroPhysics.fFg[krmodel];

  for (const auto &bc : fboundaryCMatVal) {
    const int bcMatId = bc.first;
    const int type = bc.second.first;
    REAL s_inlet = bc.second.second; // external saturation
    auto interfaceIt = fInterfaceData.find(bcMatId);
    if (interfaceIt == fInterfaceData.end()) continue;
    const TInterfaceData &bcData = interfaceIt->second;
    const int64_t nbcs = bcData.fIntegralFlux.size();
    for (int64_t ibc = 0; ibc < nbcs; ibc++) {
      const REAL fluxint = bcData.fIntegralFlux[ibc];
      const bool noflux = (fabs(fluxint) < zerotol && type == 1);
      if (noflux) continue;
      const int64_t left_index = bcData.fLeftRightVolIndex[ibc].first; // for BCs, only left index is used
      if (fluxint < 0.0) { // inlet
        REAL bw = fCellsData.fVolumeFactorWater[left_index];
        REAL bg = fCellsData.fVolumeFactorGas[left_index];
        const REAL fw_inlet = std::get<0>(fwfunc(s_inlet, bw, bg));
        const REAL fg_inlet = std::get<0>(fgfunc(s_inlet, bw, bg));
        fWaterMassIn += -rhowRef * fw_inlet * fluxint * dt;
        fGasMassIn += -rhogRef * fg_inlet * fluxint * dt;
      } else { // outlet
        const REAL fw_L = fCellsData.fWaterfractionalflow[left_index];
        const REAL fg_L = fCellsData.fGasfractionalflow[left_index];
        fWaterMassOut += rhowRef * fw_L * fluxint * dt;
        fGasMassOut += rhogRef * fg_L * fluxint * dt;
      }
    }
  }
}

void TSFAlgebraicTransport::CheckMassBalance(REAL time, std::ostream &out) {
  // error = initial + in - out - current; relative to the largest quantity involved
  auto relative = [](REAL error, REAL initial, REAL in, REAL current) {
    const REAL scale = std::max(std::max(fabs(initial), fabs(in)), fabs(current));
    return scale > 0.0 ? error / scale : 0.0;
  };
  const REAL water_mass_error = fInitialWaterMass + fWaterMassIn - fWaterMassOut - fWaterMass;
  const REAL gas_mass_error = fInitialGasMass + fGasMassIn - fGasMassOut - fGasMass;

  out << "-------------------- Mass Balance at time " << time << " --------------------" << std::endl;
  out << "Water:" << std::endl;
  out << "  Initial mass:           " << fInitialWaterMass << std::endl;
  out << "  Accumulated mass in:    " << fWaterMassIn << std::endl;
  out << "  Accumulated mass out:   " << fWaterMassOut << std::endl;
  out << "  Current mass in domain: " << fWaterMass << std::endl;
  out << "  Balance error (initial + in - out - current): " << water_mass_error
      << " (relative: " << relative(water_mass_error, fInitialWaterMass, fWaterMassIn, fWaterMass) << ")" << std::endl;
  out << "Gas:" << std::endl;
  out << "  Initial mass:           " << fInitialGasMass << std::endl;
  out << "  Accumulated mass in:    " << fGasMassIn << std::endl;
  out << "  Accumulated mass out:   " << fGasMassOut << std::endl;
  out << "  Current mass in domain: " << fGasMass << std::endl;
  out << "  Balance error (initial + in - out - current): " << gas_mass_error
      << " (relative: " << relative(gas_mass_error, fInitialGasMass, fGasMassIn, fGasMass) << ")" << std::endl;
}

void TSFAlgebraicTransport::UpdateInterfacesIntegratedFlux(int matid) {

  if (fInterfaceData.find(matid) == fInterfaceData.end()) return;
  int nels = fInterfaceData[matid].fCoefficientsFlux.size();
  if (nels == 0) return;
  std::vector<REAL> val = fInterfaceData[matid].fCoefficientsFlux[0];
  fInterfaceData[matid].fIntegralFlux = val;
  for (int i = 1; i < nels; i++) {
    int np = fInterfaceData[matid].fCoefficientsFlux[i].size();

    for (int index = 0; index < np; index++) {
      REAL val = fInterfaceData[matid].fCoefficientsFlux[i][index];
      fInterfaceData[matid].fIntegralFlux[index] += val;
    }
  }
}

void TSFAlgebraicTransport::Contribute(int cellId, TPZFMatrix<REAL> &ek, TPZFMatrix<REAL> &ef) {

  REAL sat = fCellsData.fSaturation[cellId];
  REAL satLast = fCellsData.fSaturationLastState[cellId];
  REAL bw = fCellsData.fVolumeFactorWater[cellId];
  REAL bwLast = fCellsData.fVolumeFactorWaterLastState[cellId];
  REAL phi = fCellsData.fPorosity[cellId];
#ifdef PZDEBUG
  if (std::abs(phi) < 1e-12) DebugStop();
#endif
  ef(0) = -fCellsData.fVolume[cellId] * phi * ((sat / bw) - (satLast / bwLast)); // bw is constant
  ek(0, 0) = fCellsData.fVolume[cellId] * phi / bw;
}

void TSFAlgebraicTransport::ContributeResidual(int cellId, TPZFMatrix<REAL> &ef) {
  REAL sat = fCellsData.fSaturation[cellId];
  REAL satLast = fCellsData.fSaturationLastState[cellId];
  REAL bw = fCellsData.fVolumeFactorWater[cellId];
  REAL bwLast = fCellsData.fVolumeFactorWaterLastState[cellId];
  REAL phi = fCellsData.fPorosity[cellId];
#ifdef PZDEBUG
  if (std::abs(phi) < 1e-12) DebugStop();
#endif
  ef(0) = -fCellsData.fVolume[cellId] * phi * ((sat / bw) - (satLast / bwLast)); // bw is constant
}

void TSFAlgebraicTransport::ContributeInterface(int interfaceId, int interfaceMatId, TPZFMatrix<REAL> &ek, TPZFMatrix<REAL> &ef) {
  std::pair<int64_t, int64_t> lr_index = fInterfaceData[interfaceMatId].fLeftRightVolIndex[interfaceId];

  REAL fluxint = 1.0 * fInterfaceData[interfaceMatId].fIntegralFlux[interfaceId];
  REAL fw_L = fCellsData.fWaterfractionalflow[lr_index.first];
  REAL fw_R = fCellsData.fWaterfractionalflow[lr_index.second];
  REAL dfwSw_L = fCellsData.fDerivativeWfractionalflow[lr_index.first];
  REAL dfwSw_R = fCellsData.fDerivativeWfractionalflow[lr_index.second];

  // upwind  matrix
  REAL beta = 0.0;
  if (fluxint > 0.0) {
    beta = 1.0;
  }

  REAL dt = fCellsData.fSimData->fTNumerics.fDt;

  ef(0) = -1.0 * (beta * fw_L + (1.0 - beta) * fw_R) * fluxint * dt;
  ef(1) = +1.0 * (beta * fw_L + (1.0 - beta) * fw_R) * fluxint * dt;

  ek(0, 0) = +1.0 * dfwSw_L * beta * fluxint * dt;
  ek(0, 1) = +1.0 * dfwSw_R * (1.0 - beta) * fluxint * dt;
  ek(1, 0) = -1.0 * dfwSw_L * beta * fluxint * dt;
  ek(1, 1) = -1.0 * dfwSw_R * (1.0 - beta) * fluxint * dt;

  // IHU matrix
  REAL area = fInterfaceData[interfaceMatId].fArea[interfaceId];
  REAL rhow_L = fCellsData.fDensityWater[lr_index.first];
  REAL rhow_R = fCellsData.fDensityWater[lr_index.second];
  REAL rhog_L = fCellsData.fDensityGas[lr_index.first];
  REAL rhog_R = fCellsData.fDensityGas[lr_index.second];
  REAL fg_L = fCellsData.fGasfractionalflow[lr_index.first];
  REAL fg_R = fCellsData.fGasfractionalflow[lr_index.second];
  REAL dfgSw_L = fCellsData.fDerivativeGfractionalflow[lr_index.first];
  REAL dfgSw_R = fCellsData.fDerivativeGfractionalflow[lr_index.second];
  REAL lambda_L = fCellsData.fLambda[lr_index.first];
  REAL lambda_R = fCellsData.fLambda[lr_index.second];
  REAL dlambda_L = fCellsData.fDlambdaWaterdsw[lr_index.first] + fCellsData.fDlambdaGasdsw[lr_index.first];
  REAL dlambda_R = fCellsData.fDlambdaWaterdsw[lr_index.second] + fCellsData.fDlambdaGasdsw[lr_index.second];

  std::tuple<REAL, REAL, REAL> normal = fInterfaceData[interfaceMatId].fNormalFaceDirection[interfaceId];

  TPZManVector<REAL, 3> n(3, 0.0);
  n[0] = std::get<0>(normal);
  n[1] = std::get<1>(normal);
  n[2] = std::get<2>(normal);

  TPZManVector<REAL, 3> gravity = fCellsData.fSimData->fTNumerics.fGravity;
  REAL g_dot_n = n[0] * gravity[0] + n[1] * gravity[1] + n[2] * gravity[2];
  // Harmonic average of the left/right cell permeabilities (exact for homogeneous permeability)
  REAL kappa = HarmonicAverage(fCellsData.fKappa[lr_index.first], fCellsData.fKappa[lr_index.second]);
  REAL kappa_dot_g_dot_n = kappa * g_dot_n;

  beta = 0.0;
  if (g_dot_n > 0.0) {
    beta = 1.0;
  }
  REAL fstar = beta * fw_L * fg_R + (1.0 - beta) * fw_R * fg_L;
  REAL dfstar_dswL = beta * dfwSw_L * fg_R + (1.0 - beta) * fw_R * dfgSw_L;
  REAL dfstar_dswR = beta * fw_L * dfgSw_R + (1.0 - beta) * dfwSw_R * fg_L;
  REAL lambda_star = beta * lambda_L + (1.0 - beta) * lambda_R;
  REAL dflambdaStar_dswL = beta * dlambda_L;
  REAL dflambdaStar_dswR = (1.0 - beta) * dlambda_R;

  ef(0) += -fstar * lambda_star * kappa_dot_g_dot_n * (rhow_L - rhog_L) * dt * area;
  ef(1) += +fstar * lambda_star * kappa_dot_g_dot_n * (rhow_R - rhog_R) * dt * area;

  ek(0, 0) += (dfstar_dswL * lambda_star + fstar * dflambdaStar_dswL) * kappa_dot_g_dot_n * (rhow_L - rhog_L) * dt * area;
  ek(0, 1) += (dfstar_dswR * lambda_star + fstar * dflambdaStar_dswR) * kappa_dot_g_dot_n * (rhow_L - rhog_L) * dt * area;
  ek(1, 0) += -(dfstar_dswL * lambda_star + fstar * dflambdaStar_dswL) * kappa_dot_g_dot_n * (rhow_R - rhog_R) * dt * area;
  ek(1, 1) += -(dfstar_dswR * lambda_star + fstar * dflambdaStar_dswR) * kappa_dot_g_dot_n * (rhow_R - rhog_R) * dt * area;
}

void TSFAlgebraicTransport::ContributeInterfaceResidual(int interfaceId, int interfaceMatId, TPZFMatrix<REAL> &ef) {
  std::pair<int64_t, int64_t> lr_index = fInterfaceData[interfaceMatId].fLeftRightVolIndex[interfaceId];
  REAL fluxint = fInterfaceData[interfaceMatId].fIntegralFlux[interfaceId];
  REAL fw_L = fCellsData.fWaterfractionalflow[lr_index.first];
  REAL fw_R = fCellsData.fWaterfractionalflow[lr_index.second];

  REAL dt = fCellsData.fSimData->fTNumerics.fDt;

  // upwind
  REAL beta = 0.0;
  if (fluxint > 0.0) {
    beta = 1.0;
  }

  ef(0) = -1.0 * (beta * fw_L + (1.0 - beta) * fw_R) * fluxint * dt;
  ef(1) = +1.0 * (beta * fw_L + (1.0 - beta) * fw_R) * fluxint * dt;

  // IHU
  REAL area = fInterfaceData[interfaceMatId].fArea[interfaceId];
  REAL rhow_L = fCellsData.fDensityWater[lr_index.first];
  REAL rhow_R = fCellsData.fDensityWater[lr_index.second];
  REAL rhog_L = fCellsData.fDensityGas[lr_index.first];
  REAL rhog_R = fCellsData.fDensityGas[lr_index.second];
  REAL fg_L = fCellsData.fGasfractionalflow[lr_index.first];
  REAL fg_R = fCellsData.fGasfractionalflow[lr_index.second];
  REAL lambda_L = fCellsData.fLambda[lr_index.first];
  REAL lambda_R = fCellsData.fLambda[lr_index.second];

  std::tuple<REAL, REAL, REAL> normal = fInterfaceData[interfaceMatId].fNormalFaceDirection[interfaceId];

  TPZManVector<REAL, 3> n(3, 0.0);
  n[0] = std::get<0>(normal);
  n[1] = std::get<1>(normal);
  n[2] = std::get<2>(normal);

  TPZManVector<REAL, 3> gravity = fCellsData.fSimData->fTNumerics.fGravity;
  REAL g_dot_n = n[0] * gravity[0] + n[1] * gravity[1] + n[2] * gravity[2];
  // Harmonic average of the left/right cell permeabilities (exact for homogeneous permeability)
  REAL kappa = HarmonicAverage(fCellsData.fKappa[lr_index.first], fCellsData.fKappa[lr_index.second]);
  REAL kappa_dot_g_dot_n = kappa * g_dot_n;

  beta = 0.0;
  if (g_dot_n > 0.0) {
    beta = 1.0;
  }
  REAL fstar = beta * fw_L * fg_R + (1.0 - beta) * fw_R * fg_L;
  REAL lambda_star = beta * lambda_L + (1.0 - beta) * lambda_R;

  ef(0) += -fstar * lambda_star * kappa_dot_g_dot_n * (rhow_L - rhog_L) * dt * area;
  ef(1) += +fstar * lambda_star * kappa_dot_g_dot_n * (rhow_R - rhog_R) * dt * area;
}

void TSFAlgebraicTransport::ContributeBC(int bcId, int bcMatId, TPZFMatrix<REAL> &ek, TPZFMatrix<REAL> &ef) {
  std::pair<int64_t, int64_t> lr_index = fInterfaceData[bcMatId].fLeftRightVolIndex[bcId];
  REAL left_index = lr_index.first; // for BCs, only left index is used

  REAL fluxint = fInterfaceData[bcMatId].fIntegralFlux[bcId];
  REAL zerotol = 1.e-10;
  REAL bw = fCellsData.fVolumeFactorWater[left_index];
  REAL bg = fCellsData.fVolumeFactorGas[left_index];
  int type = fboundaryCMatVal[bcMatId].first;
  REAL dt = fCellsData.fSimData->fTNumerics.fDt;
  const bool noflux = (fabs(fluxint) < zerotol && type == 1) ? true : false;

  if (fluxint < 0.0 && !noflux) {                    // inlet
    REAL s_inlet = fboundaryCMatVal[bcMatId].second; // external saturation
    int krmodel = fCellsData.fSimData->fTPetroPhysics.fKrModel;
    auto fwf = fCellsData.fSimData->fTPetroPhysics.fFw[krmodel];
    REAL fw_inlet = std::get<0>(fwf(s_inlet, bw, bg)); // not sure about passing bw and bg related to the left cell. Should it be computed according to injection pressure?
    ef(0, 0) = -fw_inlet * fluxint * dt;
  } else if (!noflux) { // outlet
    REAL fw_L = fCellsData.fWaterfractionalflow[lr_index.first];
    REAL dfwSw_L = fCellsData.fDerivativeWfractionalflow[lr_index.first];
    ef(0, 0) = -fw_L * fluxint * dt;
    ek(0, 0) = dfwSw_L * fluxint * dt;
  }
}