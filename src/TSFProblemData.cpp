//
//  Created by Giovane Avancini on 05/09/25.
//

#include "TSFProblemData.h"
#include <filesystem>

TSFProblemData::TSFProblemData() : fTGeometry(), fTPetroPhysics(), fTFluidProperties(), fTReservoirProperties(), fTBoundaryConditions(), fTNumerics(), fTPostProcess() {}

TSFProblemData::TSFProblemData(const TSFProblemData &other) {
  fTGeometry = other.fTGeometry;
  fTPetroPhysics = other.fTPetroPhysics;
  fTFluidProperties = other.fTFluidProperties;
  fTReservoirProperties = other.fTReservoirProperties;
  fTBoundaryConditions = other.fTBoundaryConditions;
  fTNumerics = other.fTNumerics;
  fTPostProcess = other.fTPostProcess;
  fSimulationName = other.fSimulationName;
}

TSFProblemData &TSFProblemData::operator=(const TSFProblemData &other) {
  if (this != &other) // prevent self-assignment
  {
    fTGeometry = other.fTGeometry;
    fTPetroPhysics = other.fTPetroPhysics;
    fTFluidProperties = other.fTFluidProperties;
    fTReservoirProperties = other.fTReservoirProperties;
    fTBoundaryConditions = other.fTBoundaryConditions;
    fTNumerics = other.fTNumerics;
    fTPostProcess = other.fTPostProcess;
    fSimulationName = other.fSimulationName;
  }
  return *this;
}

TSFProblemData::~TSFProblemData() {
  std::cout << __PRETTY_FUNCTION__ << std::endl;
}

void TSFProblemData::Write(TPZStream &buf, int withclassid) const {
  DebugStop();
}

void TSFProblemData::Read(TPZStream &buf, void *context) {
  DebugStop();
}

int TSFProblemData::ClassId() const {
  DebugStop();
  return 1;
}

void TSFProblemData::TFluidProperties::CreateLinearDensityFunction() {
  fWaterDensityFunc = [this](REAL &p) {
    REAL dp = p - fReferencePressure;
    REAL rho = fWaterDensityRef * (1. + fWaterCompressibility * dp);
    REAL drho_dp = fWaterCompressibility * fWaterDensityRef;
    std::tuple<REAL, REAL> valderiv(rho, drho_dp);
    return valderiv;
  };
  fGasDensityFunc = [this](REAL &p) {
    REAL dp = p - fReferencePressure;
    REAL rho = fGasDensityRef * (1. + fGasCompressibility * dp);
    REAL drho_dp = fGasCompressibility * fGasDensityRef;
    std::tuple<REAL, REAL> valderiv(rho, drho_dp);
    return valderiv;
  };
}

void TSFProblemData::TFluidProperties::CreateExponentialDensityFunction() {
  fWaterDensityFunc = [this](REAL &p) {
    REAL dp = p - fReferencePressure;
    REAL rho = fWaterDensityRef * std::exp(std::exp((fWaterCompressibility * (dp))));

    REAL drho_dp = fWaterCompressibility * fWaterDensityRef * std::exp(std::exp((fWaterCompressibility * (dp))));
    std::tuple<REAL, REAL> valderiv(rho, drho_dp);
    return valderiv;
  };

  fGasDensityFunc = [this](REAL &p) {
    REAL dp = p - fReferencePressure;
    REAL rho = fGasDensityRef * std::exp(((fGasCompressibility * (dp))));

    REAL drho_dp = fGasCompressibility * fGasDensityRef * std::exp(((fGasCompressibility * (dp))));
    std::tuple<REAL, REAL> valderiv(rho, drho_dp);
    return valderiv;
  };
}

void TSFProblemData::TPetroPhysics::CreateLinearKrModel() {
  REAL swr = fSwr;
  REAL sgr = fSgr;

  fKrw[0] = [swr](REAL &sw) {
    REAL krw = 0;
    REAL dkrw = 0;
    if (sw > swr) {
      krw = (sw - swr) / (1. - swr);
      dkrw = 1.0 / (1. - swr);
    }
    std::tuple<REAL, REAL> valderiv(krw, dkrw);
    return valderiv;
  };

  fKrg[0] = [sgr](REAL &sw) {
    REAL sg = 1 - sw;
    REAL krg = 0;
    REAL dkrg = 0;
    if (sg > sgr) {
      krg = (sg - sgr) / (1. - sgr);
      dkrg = -1.0 / (1. - sgr);
    }
    std::tuple<REAL, REAL> valderiv(krg, dkrg);
    return valderiv;
  };
  UpdateLambdasAndFracFlows(0);
}

void TSFProblemData::TPetroPhysics::CreateQuadraticKrModel() {
  REAL swr = fSwr;
  REAL sgr = fSgr;

  fKrw[1] = [swr](REAL &sw) {
    REAL krw = 0;
    REAL dkrw = 0;
    if (sw > swr) {
      krw = (sw - swr) * (sw - swr) / ((1. - swr) * (1. - swr));
      dkrw = (2 * (sw - swr)) / ((1. - swr) * (1. - swr));
    }
    std::tuple<REAL, REAL> valderiv(krw, dkrw);
    return valderiv;
  };

  fKrg[1] = [sgr](REAL &sw) {
    REAL sg = 1 - sw;
    REAL krg = 0;
    REAL dkrg = 0;
    if (sg > sgr) {
      krg = (sg - sgr) * (sg - sgr) / ((1. - sgr) * (1. - sgr));
      dkrg = -(2 * (sg - sgr)) / ((1. - sgr) * (1. - sgr));
    }
    std::tuple<REAL, REAL> valderiv(krg, dkrg);
    return valderiv;
  };
  UpdateLambdasAndFracFlows(1);
}

void TSFProblemData::TPetroPhysics::UpdateLambdasAndFracFlows(int krModel) {
  fLambdaw[krModel] = [this, krModel](REAL &sw, REAL &bw) {
    std::tuple<REAL, REAL> krwvalderiv = fKrw[krModel](sw);
    auto krw = std::get<0>(krwvalderiv);
    REAL dkrw = std::get<1>(krwvalderiv);
    REAL lambdaw = krw / (fWaterViscosity * bw);
    REAL dlambdawdsw = dkrw / (fWaterViscosity * bw);
    std::tuple<REAL, REAL> valderiv(lambdaw, dlambdawdsw);
    return valderiv;
  };

  fLambdag[krModel] = [this, krModel](REAL &sw, REAL &bg) {
    std::tuple<REAL, REAL> krwvalderiv = fKrg[krModel](sw);
    auto krg = std::get<0>(krwvalderiv);
    REAL dkrg = std::get<1>(krwvalderiv);
    REAL lambdag = krg / (fGasViscosity * bg);
    REAL dlambdagdsw = dkrg / (fGasViscosity * bg);
    std::tuple<REAL, REAL> valderiv(lambdag, dlambdagdsw);
    return valderiv;
  };

  fLambdaTotal[krModel] = [this, krModel](REAL &sw, REAL &bw, REAL &bg) {
    std::tuple<REAL, REAL> lambdaWvalderiv = fLambdaw[krModel](sw, bw);
    std::tuple<REAL, REAL> lambdaGvalderiv = fLambdag[krModel](sw, bg);
    REAL lambdaw = std::get<0>(lambdaWvalderiv);
    REAL dlambdawdsw = std::get<1>(lambdaWvalderiv);
    REAL lambdag = std::get<0>(lambdaGvalderiv);
    REAL dlambdagdsw = std::get<1>(lambdaGvalderiv);
    REAL lambdaTotal = lambdaw + lambdag;
    REAL dlambdaTotaldsw = dlambdawdsw + dlambdagdsw;
    std::tuple<REAL, REAL> valderiv(lambdaTotal, dlambdaTotaldsw);
    return valderiv;
  };

  fFw[krModel] = [this, krModel](REAL &sw, REAL &bw, REAL &bg) {
    std::tuple<REAL, REAL> lambdaWvalderiv = fLambdaw[krModel](sw, bw);
    std::tuple<REAL, REAL> lambdaTotalvalderiv = fLambdaTotal[krModel](sw, bw, bg);
    REAL lambdaw = std::get<0>(lambdaWvalderiv);
    REAL dlambdawdsw = std::get<1>(lambdaWvalderiv);
    REAL lambdaTotal = std::get<0>(lambdaTotalvalderiv);
    REAL dlambdaTotaldsw = std::get<1>(lambdaTotalvalderiv);
    REAL fracflow = lambdaw / lambdaTotal;
    REAL dfracflowdsw = (dlambdawdsw / lambdaTotal) - ((lambdaw * dlambdaTotaldsw) / (lambdaTotal * lambdaTotal));
    std::tuple<REAL, REAL> valderiv(fracflow, dfracflowdsw);
    return valderiv;
  };

  fFg[krModel] = [this, krModel](REAL &sw, REAL &bw, REAL &bg) {
    std::tuple<REAL, REAL> lambdaGvalderiv = fLambdag[krModel](sw, bg);
    std::tuple<REAL, REAL> lambdaTotalvalderiv = fLambdaTotal[krModel](sw, bw, bg);
    REAL lambdag = std::get<0>(lambdaGvalderiv);
    REAL dlambdagdsw = std::get<1>(lambdaGvalderiv);
    REAL lambdaTotal = std::get<0>(lambdaTotalvalderiv);
    REAL dlambdaTotaldsw = std::get<1>(lambdaTotalvalderiv);
    REAL fracflow = lambdag / lambdaTotal;
    REAL dfracflowdsw = (dlambdagdsw / lambdaTotal) - ((lambdag * dlambdaTotaldsw) / (lambdaTotal * lambdaTotal));
    std::tuple<REAL, REAL> valderiv(fracflow, dfracflowdsw);
    return valderiv;
  };
}

void TSFProblemData::ReadJSONFile(std::string filename) {
  using json = nlohmann::json;

  std::string jsonpath = std::string(INPUTDIR) + "/" + filename;
  std::ifstream filejson(jsonpath);
  json input = json::parse(filejson, nullptr, true, true); // to ignore comments in json file

  // ------------------------ Getting number of domains and fractures ------------------------
  if (input.find("UseGMsh") == input.end()) DebugStop();
  fTGeometry.fUseGMsh = input["UseGMsh"];
  if (input["UseGMsh"])
    fTGeometry.fGmshFile = input["MshFile"];
  if (input.find("Domains") == input.end()) DebugStop();
  fTGeometry.fDimension = input["Dimension"];

  // ------------------------ Reading 3D Domain matids ------------------------
  for (auto &domain : input["Domains"]) {
    if (domain.find("matid") == domain.end()) DebugStop();
    if (domain.find("name") == domain.end()) DebugStop();
    if (domain.find("K") == domain.end()) DebugStop();
    if (domain.find("phi") == domain.end()) DebugStop();
    const int matid = domain["matid"];
    const std::string name = domain["name"];
    const REAL permeability = domain["K"];
    const REAL phi = domain["phi"];
    fTGeometry.fDomainNameAndMatId[name] = matid;
    fTReservoirProperties.fPorosityAndPermeability[matid] = std::make_pair(phi, permeability);

    // the y-dependent permeability belongs to the reservoir, not to a domain
    if (domain.contains("VariableK") || domain.contains("KInterpolation") || domain.contains("KBottom") || domain.contains("KTop")) {
      std::cerr << "TSFProblemData: domain \"" << name << "\" defines a variable permeability; it is now given once for "
                << "the reservoir in \"ReservoirProperties\": {\"VariablePermeability\": {...}}" << std::endl;
      DebugStop();
    }
  }

  // ------------------------ Reading 3D Domain BC matids ------------------------
  if (input.find("Boundary") == input.end()) DebugStop();
  std::map<int, std::pair<int, REAL>> &BCDarcyMatIdToTypeValue = fTBoundaryConditions.fBCDarcyMatIdToTypeValue;
  std::map<int, std::pair<int, ForcingFunctionBCType<REAL>>> &BCDarcyMatIdToFunctionId = fTBoundaryConditions.fBCDarcyMatIdToFunctionId;
  std::map<int, std::pair<int, REAL>> &BCTransportMatIdToTypeValue = fTBoundaryConditions.fBCTransportMatIdToTypeValue;
  std::map<int, std::pair<int, ForcingFunctionBCType<REAL>>> &BCTransportMatIdToFunctionId = fTBoundaryConditions.fBCTransportMatIdToFunctionId;
  for (auto &bc : input["Boundary"]) {
    if (bc.find("matid") == bc.end()) DebugStop();
    if (bc.find("type") == bc.end()) DebugStop();
    if (bc.find("value") == bc.end()) DebugStop();
    if (bc.find("name") == bc.end()) DebugStop();
    const int matid = bc["matid"];
    const int type = bc["type"];
    const REAL value = bc["value"];
    const std::string name = bc["name"];
    int functionID = 0;
    if (bc.find("functionID") != bc.end()) {
      functionID = bc["functionID"];
    }
    REAL external_saturation = 0.0;
    int saturation_functionID = 0;
    if (bc.find("ExternalSaturation") == bc.end()) DebugStop();
    external_saturation = bc["ExternalSaturation"];
    if (bc.find("SaturationFunctionID") != bc.end()) {
      saturation_functionID = bc["SaturationFunctionID"];
    }
    fTBoundaryConditions.fDomainNameAndMatId[name] = matid;
    if (BCDarcyMatIdToTypeValue.find(matid) != BCDarcyMatIdToTypeValue.end()) DebugStop();
    BCDarcyMatIdToTypeValue[matid] = std::make_pair(type, value);
    TSFFunctionsGenerator functionGen;
    TSFFunctionsGenerator::EDarcyBCFunctionType darcy_functionType = bc["functionID"];
    // for a flowrate (type 2) condition the value is the flowrate, so the function gives only the hydrostatic part (p0 = 0)
    functionGen.SetDarcyBCFuncType(darcy_functionType, type == 2 ? 0.0 : value);
    if (darcy_functionType == TSFFunctionsGenerator::EDarcyBCFunctionType::EHydrostaticPressure) {
      // The fluid column outside the boundary is a mixture given by the external saturation.
      if (input.find("Numerics") == input.end() || input["Numerics"].find("Gravity") == input["Numerics"].end()) DebugStop();
      if (input.find("FluidProperties") == input.end()) DebugStop();
      auto fluid = input["FluidProperties"];
      if (fluid.find("WaterDensity") == fluid.end() || fluid.find("GasDensity") == fluid.end()) DebugStop();
      const REAL rho_w = fluid["WaterDensity"];
      const REAL rho_g = fluid["GasDensity"];
      const REAL density = external_saturation * rho_w + (1.0 - external_saturation) * rho_g;
      TPZManVector<REAL, 3> gravity(3, 0.0);
      for (int i = 0; i < 3; i++) {
        gravity[i] = input["Numerics"]["Gravity"][i];
      }
      functionGen.SetHydrostaticParameters(density, gravity);
    }
    auto darcyBCfunc = functionGen.CreateDarcyBC();
    BCDarcyMatIdToFunctionId[matid] = std::make_pair(functionID, darcyBCfunc);
    TSFFunctionsGenerator::ETransportBCFunctionType transport_functionType = bc["SaturationFunctionID"];
    functionGen.SetTransportBCFuncType(transport_functionType);
    auto transportBCfunc = functionGen.CreateTransportBC();
    BCTransportMatIdToTypeValue[matid] = std::make_pair(type, external_saturation);
    BCTransportMatIdToFunctionId[matid] = std::make_pair(saturation_functionID, transportBCfunc);
  }

  // ------------------------ Numerics Parameters ------------------------
  if (input.find("Numerics") != input.end()) {
    auto numerics = input["Numerics"];
    if (numerics.find("AnalysisType") == numerics.end()) DebugStop();
    fTNumerics.fAnalysisType = numerics["AnalysisType"];
    if (numerics.find("FluxOrder") != numerics.end())
      fTNumerics.fFluxOrder = numerics["FluxOrder"];
    if (numerics.find("DeltaT") == numerics.end()) DebugStop();
    fTNumerics.fDt = numerics["DeltaT"];
    if (numerics.find("NSteps") == numerics.end()) DebugStop();
    fTNumerics.fNSteps = numerics["NSteps"];
    if (numerics.find("Gravity") == numerics.end()) DebugStop();
    TPZManVector<REAL, 3> grav(3, 0.0);
    for (int i = 0; i < 3; i++) {
      grav[i] = numerics["Gravity"][i];
    }
    fTNumerics.fGravity = grav;

    fTNumerics.fResTolTransport = 1.e-6;
    fTNumerics.fCorrTolTransport = 1.e-6;
    fTNumerics.fResTolDarcy = 1.e-6;
    fTNumerics.fCorrTolDarcy = 1.e-6;
    fTNumerics.fFourApproxSpaces = true;
    fTNumerics.fMaxIterSFI = 10;
    fTNumerics.fTolSFI = 1.e-6;
    fTNumerics.fMaxIterDarcy = 10;
    fTNumerics.fMaxIterTransport = 10;
    if (numerics.find("IsAxisymmetric") != numerics.end()) {
      fTNumerics.fIsAxisymmetric = numerics["IsAxisymmetric"];
    }
#ifdef PZDEBUG
    if (fTNumerics.fIsAxisymmetric && fTGeometry.fDimension != 2) {
      std::cout << "Trying to run an axisymmetric simulation with a non-2D geometry." << std::endl;
      DebugStop();
    }
#endif
    if (numerics.find("IsLinearTrace") != numerics.end()) {
      fTNumerics.fIsLinearTrace = numerics["IsLinearTrace"];
    }
    if (numerics.find("FourApproxSpaces") != numerics.end()) {
      fTNumerics.fFourApproxSpaces = numerics["FourApproxSpaces"];
    }
    if (numerics.find("NThreadsDarcy") != numerics.end()) {
      fTNumerics.fNThreadsDarcy = numerics["NThreadsDarcy"];
    }
    if (numerics.find("MaxIterSFI") != numerics.end()) {
      fTNumerics.fMaxIterSFI = numerics["MaxIterSFI"];
    }
    if (numerics.find("TolSFI") != numerics.end()) {
      fTNumerics.fTolSFI = numerics["TolSFI"];
    }
    if (numerics.find("MaxIterDarcy") != numerics.end()) {
      fTNumerics.fMaxIterDarcy = numerics["MaxIterDarcy"];
    }
    if (numerics.find("ResTolDarcy") != numerics.end()) {
      fTNumerics.fResTolDarcy = numerics["ResTolDarcy"];
    }
    if (numerics.find("CorrTolDarcy") != numerics.end()) {
      fTNumerics.fCorrTolDarcy = numerics["CorrTolDarcy"];
    }
    if (numerics.find("MaxIterTransport") != numerics.end()) {
      fTNumerics.fMaxIterTransport = numerics["MaxIterTransport"];
    }
    if (numerics.find("ResTolTransport") != numerics.end()) {
      fTNumerics.fResTolTransport = numerics["ResTolTransport"];
    }
    if (numerics.find("CorrTolTransport") != numerics.end()) {
      fTNumerics.fCorrTolTransport = numerics["CorrTolTransport"];
    }
  }

  // ------------------------ Fluids Properties ------------------------
  if (input.find("FluidProperties") != input.end()) {
    auto properties = input["FluidProperties"];
    if (properties.find("WaterDensity") == properties.end()) DebugStop();
    fTFluidProperties.fWaterDensityRef = properties["WaterDensity"];
    if (properties.find("WaterViscosity") == properties.end()) DebugStop();
    fTFluidProperties.fWaterViscosity = properties["WaterViscosity"];
    if (properties.find("WaterCompressibility") == properties.end()) DebugStop();
    fTFluidProperties.fWaterCompressibility = properties["WaterCompressibility"];
    if (properties.find("GasDensity") == properties.end()) DebugStop();
    fTFluidProperties.fGasDensityRef = properties["GasDensity"];
    if (properties.find("GasViscosity") == properties.end()) DebugStop();
    fTFluidProperties.fGasViscosity = properties["GasViscosity"];
    if (properties.find("GasCompressibility") == properties.end()) DebugStop();
    fTFluidProperties.fGasCompressibility = properties["GasCompressibility"];
    if (properties.find("DensityModel") == properties.end()) DebugStop();
    if (properties["DensityModel"] == 0) {
      fTFluidProperties.CreateLinearDensityFunction();
    } else {
      fTFluidProperties.CreateExponentialDensityFunction();
    }
    if (properties.find("ReferencePressure") != properties.end()) {
      fTFluidProperties.fReferencePressure = properties["ReferencePressure"];
    }
  }

  // ------------------------ Petro Physics ------------------------
  if (input.find("PetroPhysics") != input.end()) {
    auto petro = input["PetroPhysics"];
    if (petro.find("KrModel") == petro.end()) DebugStop();
    fTPetroPhysics.fKrModel = petro["KrModel"];
    fTPetroPhysics.fSwr = petro["Swr"];
    fTPetroPhysics.fSgr = petro["Sgr"];
    fTPetroPhysics.CreateLinearKrModel();
    fTPetroPhysics.CreateQuadraticKrModel(); // It is necessary to call these methods after the residual saturations are set
    fTPetroPhysics.fWaterViscosity = fTFluidProperties.fWaterViscosity;
    fTPetroPhysics.fGasViscosity = fTFluidProperties.fGasViscosity;
  }

  // ------------------------ Reservoir Properties ------------------------
  if (input.find("ReservoirProperties") != input.end()) {
    auto reservoir = input["ReservoirProperties"];
    // Optional y-dependent permeability, the same for every domain. Two input forms:
    //  "VariablePermeability": { "NPoints": n, "YRange": [ymin, ymax], "K": [K_1, ..., K_n] }
    //      n points equally spaced in [ymin, ymax] (or explicit "Y": [y_1, ..., y_n]); ln K is interpolated.
    //      Instead of "K" the values may be given as "Log10K"; "K" may also be a single value (uniform).
    //  "VariablePermeability": { "KBottom": [y, K], "KTop": [y, K] }   (K itself interpolated linearly)
    if (reservoir.contains("VariablePermeability")) {
      auto &interp = reservoir["VariablePermeability"];
      TReservoirProperties::TVariablePermeability varK;
      varK.fIsVariable = true;
      if (interp.contains("KBottom") || interp.contains("KTop")) {
        if (!interp.contains("KBottom") || !interp.contains("KTop")) DebugStop();
        auto &kbottom = interp["KBottom"];
        auto &ktop = interp["KTop"];
        if (!kbottom.is_array() || kbottom.size() != 2 || !ktop.is_array() || ktop.size() != 2) DebugStop();
        varK.SetLinear(kbottom[0].get<REAL>(), kbottom[1].get<REAL>(), ktop[0].get<REAL>(), ktop[1].get<REAL>());
      } else {
        if (!interp.contains("NPoints")) DebugStop();
        const int npoints = interp["NPoints"];
        if (npoints < 1) DebugStop();
        std::vector<REAL> logK(npoints);
        if (interp.contains("K")) {
          auto &kval = interp["K"];
          if (kval.is_array()) {
            if (static_cast<int>(kval.size()) != npoints) DebugStop();
            for (int i = 0; i < npoints; i++) logK[i] = std::log(kval[i].get<REAL>());
          } else {
            logK.assign(npoints, std::log(kval.get<REAL>()));
          }
        } else if (interp.contains("Log10K")) {
          auto &kval = interp["Log10K"];
          if (!kval.is_array() || static_cast<int>(kval.size()) != npoints) DebugStop();
          for (int i = 0; i < npoints; i++) logK[i] = kval[i].get<REAL>() * std::log(10.0);
        } else {
          DebugStop(); // "K" or "Log10K" required
        }
        for (REAL v : logK)
          if (!std::isfinite(v)) DebugStop(); // K <= 0
        if (interp.contains("Y")) {
          auto &yval = interp["Y"];
          if (!yval.is_array() || static_cast<int>(yval.size()) != npoints) DebugStop();
          varK.fY.resize(npoints);
          for (int i = 0; i < npoints; i++) varK.fY[i] = yval[i];
          for (int i = 1; i < npoints; i++)
            if (varK.fY[i] <= varK.fY[i - 1]) DebugStop();
          varK.fLogK = logK;
        } else {
          if (!interp.contains("YRange") || interp["YRange"].size() != 2) DebugStop();
          varK.SetEquallySpaced(interp["YRange"][0].get<REAL>(), interp["YRange"][1].get<REAL>(), logK);
        }
        varK.fInterpolateLogK = true;
      }
      fTReservoirProperties.fVariablePermeability = varK;
    }
    if (reservoir.find("s0") != reservoir.end()) {
      auto s0 = reservoir["s0"];
      if (s0.find("functionType") != s0.end()) {
        TSFFunctionsGenerator::ES0FunctionType s0_functionType = s0["functionType"];
        REAL constVal = 0.0;
        if (s0.find("value") != s0.end()) {
          constVal = s0["value"];
        }
        TSFFunctionsGenerator functionGen;
        functionGen.SetS0FuncType(s0_functionType, constVal);
        auto s0func = functionGen.CreateS0();
        fTReservoirProperties.fS0Func = s0func;
      }

      if (s0.find("FileName") != s0.end()) {
        if (s0.find("functionType") != s0.end() && s0["functionType"] != 0) {
          std::cout << "ERROR: Both functionType and FileName are specified for Transport initial solution." << std::endl;
          DebugStop();
        }
        fTReservoirProperties.fS0FileName = s0["FileName"];
      }

      // PLEASE NOTE: The permeability and porosity functions can also be set here in a similar way
      // IMPLEMENT ME!
    }
    if (reservoir.find("p0") != reservoir.end()) {
      auto p0 = reservoir["p0"];
      if (p0.find("functionType") != p0.end()) {
        TSFFunctionsGenerator::EP0FunctionType p0_functionType = p0["functionType"];
        REAL constVal = 0.0;
        if (p0.find("value") != p0.end()) {
          constVal = p0["value"];
        }
        TSFFunctionsGenerator functionGen;
        functionGen.SetP0FuncType(p0_functionType, constVal);
        auto p0func = functionGen.CreateP0();
        fTReservoirProperties.fP0Func = p0func;
      }
      if (p0.find("FileName") != p0.end()) {
        if (p0.find("functionType") != p0.end() && p0["functionType"] != 0) {
          std::cout << "ERROR: Both functionType and FileName are specified for Darcy initial solution." << std::endl;
          DebugStop();
        } 
        fTReservoirProperties.fSol0FileName = p0["FileName"];
      }
    }
  }

  // ------------------------ Filter Cakes Properties ------------------------
  for (auto &filtercake : input["FilterCakeProperties"]) {
    if (filtercake.find("matid") == filtercake.end()) DebugStop();
    if (filtercake.find("Density") == filtercake.end()) DebugStop();
    if (filtercake.find("MassConcentration") == filtercake.end()) DebugStop();
    if (filtercake.find("Porosity") == filtercake.end()) DebugStop();
    if (filtercake.find("ParticleDiameter") == filtercake.end()) DebugStop();
    const int matid = filtercake["matid"];
    const std::string name = filtercake["name"];
    const REAL density = filtercake["Density"];
    const REAL C = filtercake["MassConcentration"];
    const REAL phi = filtercake["Porosity"];
    const REAL particleDiameter = filtercake["ParticleDiameter"];
    const REAL spurtLossTime = filtercake["SpurtLossTime"];
    const REAL spurtLossVolume = filtercake["SpurtLossVolume"];

    fTFilterCakeProperties.fCakeNameAndMatId[name] = matid;
    fTFilterCakeProperties.fDensity[matid] = filtercake["Density"];
    fTFilterCakeProperties.fC[matid] = filtercake["MassConcentration"];
    fTFilterCakeProperties.fPorosity[matid] = filtercake["Porosity"];
    fTFilterCakeProperties.fParticleDiameter[matid] = filtercake["ParticleDiameter"];
    fTFilterCakeProperties.fSpurtLossTime[matid] = spurtLossTime;
    fTFilterCakeProperties.fSpurtLossVolume[matid] = spurtLossVolume;
  }

  // ------------------------ Post Processing ------------------------
  fTPostProcess.fFileNameDarcy = "postdarcy.vtk";
  fTPostProcess.fFileNameTransport = "posttransport.vtk";
  if (input.find("PostProcess") != input.end()) {
    auto postprocess = input["PostProcess"];
    if (postprocess.find("DarcyFileName") != postprocess.end()) {
      fTPostProcess.fFileNameDarcy = postprocess["DarcyFileName"];
    }
    if (postprocess.find("TransportFileName") != postprocess.end()) {
      fTPostProcess.fFileNameTransport = postprocess["TransportFileName"];
    }
    if (postprocess.find("PostProcessFrequency") != postprocess.end()) {
      fTPostProcess.fPostProcessFrequency = postprocess["PostProcessFrequency"];
    }
    if (postprocess.find("SaveSolutionFrequency") != postprocess.end()) {
      fTPostProcess.fSaveSolutionFrequency = postprocess["SaveSolutionFrequency"];
    }
    if (postprocess.find("ProblemTypeInit") != postprocess.end()) {
      fTPostProcess.fProblemTypeInit = postprocess["ProblemTypeInit"];
    }
    if (postprocess.find("ProblemType") != postprocess.end()) {
      fTPostProcess.fProblemType = postprocess["ProblemType"];
    } else if (fTNumerics.fAnalysisType == 1) {
      fTPostProcess.fProblemType = 1; // If not specified, but transport problem is being solved, set it to only postprocess transport files
    } else if (fTNumerics.fAnalysisType == 2) {
      fTPostProcess.fProblemType = 2; // If not specified, but only Darcy problem is being solved, set it to only postprocess darcy files
    }
    if (postprocess.find("NThreads") != postprocess.end()) {
      fTPostProcess.fNThreads = postprocess["NThreads"];
    }
    if (postprocess.find("VTKResolution") != postprocess.end()) {
      fTPostProcess.fvtkResolution = postprocess["VTKResolution"];
    }
    if (postprocess.find("PrintDebugFiles") != postprocess.end()) {
      fTPostProcess.fPrintDebugFiles = postprocess["PrintDebugFiles"].get<bool>();
    }
  }
  TPZStack<std::string, 10> scalnames, vecnames, scalnamesTransport;
  vecnames.Push("Flux");
  scalnames.Push("Pressure");
  scalnames.Push("DivFlux");
  if (fTNumerics.fFourApproxSpaces) {
    scalnames.Push("g_average");
    scalnames.Push("p_average");
  }
  scalnamesTransport.Push("Sw");
  scalnamesTransport.Push("Sg");

  fTPostProcess.fVecnamesDarcy = vecnames;
  fTPostProcess.fScalnamesDarcy = scalnames;
  fTPostProcess.fScalnamesTransport = scalnamesTransport;

  int n_steps = fTNumerics.fNSteps;
  fTPostProcess.fFileTimeStep = fTNumerics.fDt;
  REAL dt = fTNumerics.fDt;
  REAL time = fTPostProcess.fFileTimeStep;
  const int freq = fTPostProcess.fPostProcessFrequency;
  int n_reporting_times = (n_steps) / (time * freq / dt) + 1;
  TPZStack<REAL, 100> reporting_times;
  REAL r_time = 0.0;
  int j = freq;
  for (int i = 1; i <= n_reporting_times; i++) {

    r_time = j * dt * (time / dt);
    reporting_times.push_back(r_time);
    j += freq;
  }
  fTPostProcess.fVecReportingTimes = reporting_times;

  std::filesystem::path output_dir = std::filesystem::path(filename).stem().string() + "-output";
  // results of a previous simulation with the same name are always removed
  std::filesystem::remove_all(output_dir);
  std::filesystem::create_directories(output_dir);
  std::filesystem::current_path(output_dir);
}
