//
//  Created by Giovane Avancini on 05/09/25.
//

#pragma once

#include "TPZStream.h"
#include "TSFFunctionsGenerator.h"
#include "TSFSavable.h"
#include "dirs_config.h"
#include "json.hpp"
#include "pzmanvector.h"
#include "pzstack.h"
#include <limits>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <stdio.h>
#include <tuple>
#include <vector>

/// Object that stores all data required to set up a reservoir problem
class TSFProblemData : public TSFSavable {
public:
  /// Default constructor
  TSFProblemData();

  std::string fSimulationName = "";

  /// Copy constructor
  TSFProblemData(const TSFProblemData &other);

  // Copy assignment operator
  TSFProblemData &operator=(const TSFProblemData &other);

  /// Destructor
  ~TSFProblemData();

  /// Fill data from a JSON file
  void ReadJSONFile(std::string filename);

  /// Write object state
  void Write(TPZStream &buf, int withclassid) const;

  /// Read object state
  void Read(TPZStream &buf, void *context);

  /// Read object state
  virtual int ClassId() const;

  /**
   * @brief Class that stores geometric information
   */
  class TGeometry : public TSFSavable {
  public:
    /** @brief
     Contains the  name and material for elements of a certain dimension.
     */
    std::map<std::string, int> fDomainNameAndMatId;

    /** @brief
     MaterialID of the interface element that will be inserted in the transport mesh
     */
    int fInterface_material_id = 100; // Interface material Volumetric-Volumetric

    /** @brief
     MaterialID of the interface element that will be inserted on the sandscreen elements
     */
    int fFlowrate_Interface_material_id = 200; // Interface material flowrate-pressure

    /** @brief
     MaterialID of the constant pressure element to apply the flowrate boundary condition on the sandscreen elements
     */
    int fPressure_material_id = 300; // Constant pressure material to apply flowrate BC on sandscreen elements

    /** @brief Flag to indicate if the mesh is read from a gmsh file */
    bool fUseGMsh = true;

    /** @brief gmsh file */
    std::string fGmshFile = "";

    /** @brief problem dimension */
    int fDimension = 2;

    /** @brief Default constructor */
    TGeometry() {}

    /** @brief Destructor */
    ~TGeometry() {}

    /** @brief Copy constructor */
    TGeometry(const TGeometry &other) {
      fDomainNameAndMatId = other.fDomainNameAndMatId;
      fInterface_material_id = other.fInterface_material_id;
      fFlowrate_Interface_material_id = other.fFlowrate_Interface_material_id;
      fPressure_material_id = other.fPressure_material_id;
      fUseGMsh = other.fUseGMsh;
      fGmshFile = other.fGmshFile;
      fDimension = other.fDimension;
    }
    /** @brief Copy assignment operator*/
    TGeometry &operator=(const TGeometry &other) {
      if (this != &other) // prevent self-assignment
      {
        fDomainNameAndMatId = other.fDomainNameAndMatId;
        fInterface_material_id = other.fInterface_material_id;
        fFlowrate_Interface_material_id = other.fFlowrate_Interface_material_id;
        fPressure_material_id = other.fPressure_material_id;
        fUseGMsh = other.fUseGMsh;
        fGmshFile = other.fGmshFile;
        fDimension = other.fDimension;
      }
      return *this;
    }
  };

  /**
   * @brief Class that stores PetroPhysics information, i.e. Interaction between fluid and rock.
   */

  class TPetroPhysics : public TSFSavable {
  public:
    REAL fGasViscosity;
    REAL fWaterViscosity;
    REAL fSwr;    // residual water saturation
    REAL fSgr;    // residual gas saturation
    int fKrModel; // 0 - Linear, 1 - Quadratic, 2 - Quadratic with residual

    std::vector<std::function<std::tuple<REAL, REAL>(REAL &)>> fKrg;
    std::vector<std::function<std::tuple<REAL, REAL>(REAL &)>> fKrw;
    std::vector<std::function<std::tuple<REAL, REAL>(REAL &, REAL &, REAL &)>> fFg;
    std::vector<std::function<std::tuple<REAL, REAL>(REAL &, REAL &, REAL &)>> fFw;
    std::vector<std::function<std::tuple<REAL, REAL>(REAL &, REAL &)>> fLambdaw;
    std::vector<std::function<std::tuple<REAL, REAL>(REAL &, REAL &)>> fLambdag;
    std::vector<std::function<std::tuple<REAL, REAL>(REAL &, REAL &, REAL &)>> fLambdaTotal;

    /** @brief Default constructor */
    TPetroPhysics() {
      fGasViscosity = 1.0;
      fWaterViscosity = 1.0;
      fSwr = 0.0;
      fSgr = 0.0;
      fKrModel = 0;
      fKrg.resize(2);
      fKrw.resize(2);
      fFg.resize(2);
      fFw.resize(2);
      fLambdaw.resize(2);
      fLambdag.resize(2);
      fLambdaTotal.resize(2);
    }

    /** @brief Destructor */
    ~TPetroPhysics() {
    }

    /** @brief Copy constructor */
    TPetroPhysics(const TPetroPhysics &other) {
      fGasViscosity = other.fGasViscosity;
      fWaterViscosity = other.fWaterViscosity;
      fSwr = other.fSwr;
      fSgr = other.fSgr;
      fKrModel = other.fKrModel;
      fKrg = other.fKrg;
      fKrw = other.fKrw;
      fFg = other.fFg;
      fFw = other.fFw;
      fLambdaw = other.fLambdaw;
      fLambdag = other.fLambdag;
      fLambdaTotal = other.fLambdaTotal;
    }

    /** @brief Copy assignment operator*/
    TPetroPhysics &operator=(const TPetroPhysics &other) {
      if (this != &other) // prevent self-assignment
      {
        fGasViscosity = other.fGasViscosity;
        fWaterViscosity = other.fWaterViscosity;
        fSwr = other.fSwr;
        fSgr = other.fSgr;
        fKrModel = other.fKrModel;
        fKrg = other.fKrg;
        fKrw = other.fKrw;
        fFg = other.fFg;
        fFw = other.fFw;
        fLambdaw = other.fLambdaw;
        fLambdag = other.fLambdag;
        fLambdaTotal = other.fLambdaTotal;
      }
      return *this;
    }
    void CreateLinearKrModel();
    void CreateQuadraticKrModel();
    void UpdateLambdasAndFracFlows(int krModel);
  };

  /**
   * @brief Class that stores Fluid properties. For instance density of water and Gas, compressibility of water and Gas.
   */
  class TFluidProperties : public TSFSavable {
  public:
    REAL fGasViscosity;
    REAL fWaterViscosity;
    REAL fWaterCompressibility;
    REAL fGasCompressibility;
    REAL fGasDensityRef;
    REAL fWaterDensityRef;
    REAL fReferencePressure;
    std::function<std::tuple<REAL, REAL>(REAL &)> fGasDensityFunc;
    std::function<std::tuple<REAL, REAL>(REAL &)> fWaterDensityFunc;

    /** @brief Default constructor */
    TFluidProperties() {
      fGasViscosity = 1.0;
      fWaterViscosity = 1.0;
      fGasDensityRef = 1000;
      fWaterDensityRef = 1000;
      fWaterCompressibility = 1.0e-8;
      fGasCompressibility = 1.0e-7;
      fReferencePressure = 1.013e5;
      fGasDensityFunc = 0;
      fWaterDensityFunc = 0;
      CreateLinearDensityFunction();
    }

    /** @brief Destructor */
    ~TFluidProperties() {
    }

    /** @brief Copy constructor */
    TFluidProperties(const TFluidProperties &other) {
      fGasViscosity = other.fGasViscosity;
      fWaterViscosity = other.fWaterViscosity;
      fWaterCompressibility = other.fWaterCompressibility;
      fGasCompressibility = other.fGasCompressibility;

      fReferencePressure = other.fReferencePressure;
      fGasDensityRef = other.fGasDensityRef;
      fWaterDensityRef = other.fWaterDensityRef;
      fGasDensityFunc = other.fGasDensityFunc;
      fWaterDensityFunc = other.fWaterDensityFunc;
    }

    /** @brief Copy assignment operator*/
    TFluidProperties &operator=(const TFluidProperties &other) {
      fGasViscosity = other.fGasViscosity;
      fWaterViscosity = other.fWaterViscosity;
      fWaterCompressibility = other.fWaterCompressibility;
      fGasCompressibility = other.fGasCompressibility;
      fGasDensityRef = other.fGasDensityRef;
      fWaterDensityRef = other.fWaterDensityRef;
      fReferencePressure = other.fReferencePressure;
      fGasDensityFunc = other.fGasDensityFunc;
      fWaterDensityFunc = other.fWaterDensityFunc;
      return *this;
    }
    void CreateLinearDensityFunction();
    void CreateExponentialDensityFunction();
  };

  /**
   * @brief Class that stores Reservoir rock properties. For instance permeability and porosity of the rock
   */
  class TReservoirProperties : public TSFSavable {
  public:
    /**
     * @brief Permeability varying with the y coordinate, given at n interpolation points (fY[i], ln K_i).
     *
     * Between two consecutive points ln K is interpolated linearly, so the permeability varies geometrically and
     * always stays positive.
     * Outside [fY.front(), fY.back()] the permeability is kept constant at the nearest end value.
     */
    struct TVariablePermeability {
      bool fIsVariable = false;
      std::vector<REAL> fY;    // interpolation abscissas (y coordinate), strictly increasing
      std::vector<REAL> fLogK; // natural logarithm of the permeability at fY

      // optional independent permeability of the topmost row of elements, replacing the interpolated one there.
      // fTopRowY (bottom of that row) depends on the mesh and is set by TSFApproxCreator::AddDarcyMaterials
      bool fHasTopRow = false;
      REAL fTopRowLogK = 0.0;
      REAL fTopRowY = std::numeric_limits<REAL>::max();

      int NPoints() const { return static_cast<int>(fY.size()); }

      /// n points equally spaced in [ymin, ymax] with the given ln K values (n = logK.size())
      void SetEquallySpaced(REAL ymin, REAL ymax, const std::vector<REAL> &logK) {
        const int n = static_cast<int>(logK.size());
        if (n < 1 || (n > 1 && ymax <= ymin)) DebugStop();
        fY.resize(n);
        for (int i = 0; i < n; i++) fY[i] = n == 1 ? ymin : ymin + (ymax - ymin) * REAL(i) / REAL(n - 1);
        fLogK = logK;
      }

      /// Permeability at point x
      REAL Evaluate(const TPZVec<REAL> &x) const {
        return fHasTopRow && x[1] > fTopRowY ? std::exp(fTopRowLogK) : Interpolate(x[1]);
      }

      /// Permeability interpolated at height y, regardless of the top row
      REAL Interpolate(REAL y) const {
        const int n = NPoints();
        if (n == 0 || static_cast<int>(fLogK.size()) != n) DebugStop();
        if (n == 1 || y <= fY.front()) return std::exp(fLogK.front());
        if (y >= fY.back()) return std::exp(fLogK.back());
        // first point strictly above y: y lies in [fY[i-1], fY[i])
        const int i = static_cast<int>(std::upper_bound(fY.begin(), fY.end(), y) - fY.begin());
        const REAL t = (y - fY[i - 1]) / (fY[i] - fY[i - 1]);
        return std::exp(fLogK[i - 1] + t * (fLogK[i] - fLogK[i - 1]));
      }
    };

    // associates with a material id the porosity and permeability
    std::map<int, std::pair<REAL, REAL>> fPorosityAndPermeability;

    // y-dependent permeability of the reservoir ("ReservoirProperties": {"VariablePermeability": ...}).
    // When fIsVariable it replaces the constant "K" of every domain (all Darcy materials and transport cells).
    TVariablePermeability fVariablePermeability;

    /// Make the permeability y-dependent: n = logK.size() points equally spaced in [ymin, ymax], ln K interpolated
    void SetVariablePermeability(REAL ymin, REAL ymax, const std::vector<REAL> &logK) {
      fVariablePermeability.SetEquallySpaced(ymin, ymax, logK);
      fVariablePermeability.fIsVariable = true;
    }

    /// Make the permeability y-dependent: ln K given at the strictly increasing points y, ln K interpolated
    void SetVariablePermeability(const std::vector<REAL> &y, const std::vector<REAL> &logK) {
      if (y.empty() || y.size() != logK.size()) DebugStop();
      for (size_t i = 1; i < y.size(); i++)
        if (y[i] <= y[i - 1]) DebugStop();
      fVariablePermeability.fY = y;
      fVariablePermeability.fLogK = logK;
      fVariablePermeability.fIsVariable = true;
    }

    // Function that given a point (x,y,z) returns p0 (initial pressure)
    std::function<REAL(const TPZVec<REAL> &)> fP0Func;

    // File containing an initial Darcy solution vector
    std::string fSol0FileName = "";

    // Function that given a point (x,y,z) returns s0 (initial saturation)
    std::function<REAL(const TPZVec<REAL> &)> fS0Func;

    // File containing an initial Transport solution vector
    std::string fS0FileName = "";

    // Function that given a point (x,y,z) returns porosity
    std::function<REAL(const TPZVec<REAL> &)> fPorosityFunc;

    /** @brief Default constructor */
    TReservoirProperties() {
      fPorosityAndPermeability[0] = std::make_pair(1.0, 1.0);
    }

    /** @brief Destructor */
    ~TReservoirProperties() {
    }

    /** @brief Copy constructor */
    TReservoirProperties(const TReservoirProperties &other) {
      fPorosityAndPermeability = other.fPorosityAndPermeability;
      fVariablePermeability = other.fVariablePermeability;
      fP0Func = other.fP0Func;
      fSol0FileName = other.fSol0FileName;
      fS0Func = other.fS0Func;
      fS0FileName = other.fS0FileName;
      fPorosityFunc = other.fPorosityFunc;
    }

    /** @brief Copy assignment operator*/
    TReservoirProperties &operator=(const TReservoirProperties &other) {
      fPorosityAndPermeability = other.fPorosityAndPermeability;
      fVariablePermeability = other.fVariablePermeability;
      fP0Func = other.fP0Func;
      fSol0FileName = other.fSol0FileName;
      fS0Func = other.fS0Func;
      fS0FileName = other.fS0FileName;
      fPorosityFunc = other.fPorosityFunc;
      return *this;
    }
  };

    /**
   * @brief Class that stores Filter Cake properties.
   */
  class TFilterCakeProperties : public TSFSavable {
  public:
    // associates with a material id the name of the filter cake
    std::map<std::string, int> fCakeNameAndMatId;

    // associates with a material id the density of the solid suspensions
    std::map<int, REAL> fDensity;

    // associates with a material id the mass concentration of the solid suspensions
    std::map<int, REAL> fC;

    // associates with a material id the porosity of the filter cake
    std::map<int, REAL> fPorosity;

    // associates with a material id the mean particle diameter of the solid suspensions
    std::map<int, REAL> fParticleDiameter;

    // associates with a material id the spurt loss time of the filter cake
    std::map<int, REAL> fSpurtLossTime;

    // associates with a material id the spurt loss volume of the filter cake
    std::map<int, REAL> fSpurtLossVolume;

    // Maybe define here function pointers to compute permeability through different models, e.g. Carman-Kozeny

    /** @brief Default constructor */
    TFilterCakeProperties() {}

    /** @brief Destructor */
    ~TFilterCakeProperties() {}

    /** @brief Copy constructor */
    TFilterCakeProperties(const TFilterCakeProperties &other) {
      fCakeNameAndMatId = other.fCakeNameAndMatId;
      fDensity = other.fDensity;
      fC = other.fC;
      fPorosity = other.fPorosity;
      fParticleDiameter = other.fParticleDiameter;
    }

    /** @brief Copy assignment operator*/
    TFilterCakeProperties &operator=(const TFilterCakeProperties &other) {
      fCakeNameAndMatId = other.fCakeNameAndMatId;
      fDensity = other.fDensity;
      fC = other.fC;
      fPorosity = other.fPorosity;
      fParticleDiameter = other.fParticleDiameter;
      return *this;
    }
  };

  /**
   * @brief Class that stores the boundary conditions of the problem
   */
  class TBoundaryConditions : public TSFSavable {
  public:
    std::map<std::string, int> fDomainNameAndMatId;
    /**
     * @brief Contains the boundary conditions for Darcy problem in a map. Key = matidOfBC, value = pair<typeOfBC,valueOfBC>
     */
    std::map<int, std::pair<int, REAL>> fBCDarcyMatIdToTypeValue;

    /**
     * @brief Contains the boundary conditions for Transport problem in a map. Key = matidOfBC, value = pair<typeOfBC,valueOfBC>
     */
    std::map<int, std::pair<int, REAL>> fBCTransportMatIdToTypeValue;

    /**
     * @brief Contains the functions to be applied on the boundaries in a map. Key = matidOfBC, value = functionID (0 if no function is prescribed)
     */
    std::map<int, std::pair<int, ForcingFunctionBCType<REAL>>> fBCDarcyMatIdToFunctionId;

    /**
     * @brief Contains the saturation functions to be applied on the boundaries in a map. Key = matidOfBC, value = functionID (0 if no function is prescribed)
     */
    std::map<int, std::pair<int, ForcingFunctionBCType<REAL>>> fBCTransportMatIdToFunctionId;

    /** @brief Default constructor */
    TBoundaryConditions() {}

    /** @brief Destructor */
    ~TBoundaryConditions() {
    }

    /** @brief Copy constructor */
    TBoundaryConditions(const TBoundaryConditions &other) {
      fBCDarcyMatIdToTypeValue = other.fBCDarcyMatIdToTypeValue;
      fBCTransportMatIdToTypeValue = other.fBCTransportMatIdToTypeValue;
      fDomainNameAndMatId = other.fDomainNameAndMatId;
      fBCDarcyMatIdToFunctionId = other.fBCDarcyMatIdToFunctionId;
      fBCTransportMatIdToFunctionId = other.fBCTransportMatIdToFunctionId;
    }

    /** @brief Copy assignment operator*/
    TBoundaryConditions &operator=(const TBoundaryConditions &other) {
      if (this != &other) // prevent self-assignment
      {
        fBCDarcyMatIdToTypeValue = other.fBCDarcyMatIdToTypeValue;
        fBCTransportMatIdToTypeValue = other.fBCTransportMatIdToTypeValue;
        fDomainNameAndMatId = other.fDomainNameAndMatId;
        fBCDarcyMatIdToFunctionId = other.fBCDarcyMatIdToFunctionId;
        fBCTransportMatIdToFunctionId = other.fBCTransportMatIdToFunctionId;
      }
      return *this;
    }
  };

  /**
   * @brief Class that stores the numerical parameters of the simulation
   * stores the size of the timestep
   * stores the tolerances of the iterative solver
   * stores the maximum number of iterations
   * stores the type of approximation spaces to be used
   * stores the number of threads to be used in paralel computing
   * defines polynomial orders when applying hybridization
   * defines if the mesh is going to be substructured
   */
  class TNumerics : public TSFSavable {
  public:
    /**
     * @brief time step size
     */
    REAL fDt;

    /**
     * @brief Flag to indicate the analysis type: 0 - coupled, 1 - only Darcy, 2 - only transport
     */
    int fAnalysisType;

    /**
     * @brief Order of the flux approximation for the Mixed Darcy problem
     */
    int fFluxOrder;

    /**
     * @brief Residual tolerance for Darcy
     */
    REAL fResTolDarcy;

    /**
     * @brief Residual tolerance for transport
     */
    REAL fResTolTransport;

    /**
     * @brief Correction tolerance for darcy
     */
    REAL fCorrTolDarcy;

    /**
     * @brief Correction tolerance for transport
     */
    REAL fCorrTolTransport;
    /**
     * @brief Tolerance for Sequential Fully Implicit (SFI) coupling
     */
    REAL fTolSFI;
    /**
     * @brief Maximum number of iterations per time step for darcy
     */
    int fMaxIterDarcy;

    /**
     * @brief Maximum number of iterations per time step for transport
     */
    int fMaxIterTransport;

    /**
     * @brief Maximum number of Sequential Fully Implicit (SFI) iterations per time step
     */
    int fMaxIterSFI;

    /**
     * @brief Number of time steps
     */
    int fNSteps;

    // Order of approximation for the border of the Pressure element
    int fMortarBorderElementPresOrder;
    // Order of approximation for the border of the Flux element
    int fMortarBorderElementFluxOrder;
    /**
     * @brief Directive for the use of four spaces
     */
    bool fFourApproxSpaces;

    /**
     * @brief Axisymmetric flag
     */
    bool fIsAxisymmetric;

    /**
     * @brief Linear trace flag. If true, the darcy problem is ran only once
     */
    bool fIsLinearTrace;

    /**
     * @brief Approximation space "type"
     */
    enum MSpaceType { ENone,
                      E2Space,
                      E4Space,
                      E2SpaceMHM,
                      E4SpaceMHM,
                      E4SpaceMortar,
                      E4Space1Hybridization };

    MSpaceType fSpaceType = ENone;

    TPZManVector<REAL, 3> fGravity;

    int fNThreadsDarcy = 0;

    /** @brief Default constructor */
    TNumerics() {
      fDt = 0.0;
      fAnalysisType = 2;
      fFluxOrder = 1;
      fResTolDarcy = 1.0e-4;
      fResTolTransport = 1.0e-7;
      fCorrTolDarcy = 1.0e-4;
      fCorrTolTransport = 1.0e-7;
      fMaxIterDarcy = 0;
      fMaxIterTransport = 0;
      fMaxIterSFI = 0;
      fTolSFI = 1.0e-3;
      fNSteps = 0;
      fFourApproxSpaces = false;
      fIsAxisymmetric = false;
      fIsLinearTrace = true;
      fSpaceType = ENone;
      fGravity.Resize(3, 0.0);
      fNThreadsDarcy = 0;
      fMortarBorderElementPresOrder = 0;
      fMortarBorderElementFluxOrder = 0;
    }
    /** @brief Destructor */
    ~TNumerics() {
    }

    /** @brief Copy constructor */
    TNumerics(const TNumerics &other) {
      fDt = other.fDt;
      fAnalysisType = other.fAnalysisType;
      fFluxOrder = other.fFluxOrder;
      fResTolDarcy = other.fResTolDarcy;
      fResTolTransport = other.fResTolTransport;
      fCorrTolDarcy = other.fCorrTolDarcy;
      fCorrTolTransport = other.fCorrTolTransport;
      fMaxIterDarcy = other.fMaxIterDarcy;
      fMaxIterTransport = other.fMaxIterTransport;
      fMaxIterSFI = other.fMaxIterSFI;
      fTolSFI = other.fTolSFI;
      fNSteps = other.fNSteps;
      fFourApproxSpaces = other.fFourApproxSpaces;
      fIsAxisymmetric = other.fIsAxisymmetric;
      fIsLinearTrace = other.fIsLinearTrace;
      fSpaceType = other.fSpaceType;
      fGravity = other.fGravity;
      fNThreadsDarcy = other.fNThreadsDarcy;
      fMortarBorderElementPresOrder = other.fMortarBorderElementPresOrder;
      fMortarBorderElementFluxOrder = other.fMortarBorderElementFluxOrder;
    }

    /** @brief Copy assignment operator*/
    TNumerics &operator=(const TNumerics &other) {
      // check for self-assignment
      if (&other == this) {
        return *this;
      }

      fDt = other.fDt;
      fAnalysisType = other.fAnalysisType;
      fFluxOrder = other.fFluxOrder;
      fResTolDarcy = other.fResTolDarcy;
      fResTolTransport = other.fResTolTransport;
      fCorrTolDarcy = other.fCorrTolDarcy;
      fCorrTolTransport = other.fCorrTolTransport;
      fMaxIterDarcy = other.fMaxIterDarcy;
      fMaxIterTransport = other.fMaxIterTransport;
      fMaxIterSFI = other.fMaxIterSFI;
      fTolSFI = other.fTolSFI;
      fNSteps = other.fNSteps;
      fFourApproxSpaces = other.fFourApproxSpaces;
      fIsAxisymmetric = other.fIsAxisymmetric;
      fIsLinearTrace = other.fIsLinearTrace;
      fSpaceType = other.fSpaceType;
      fGravity = other.fGravity;
      fNThreadsDarcy = other.fNThreadsDarcy;
      fMortarBorderElementPresOrder = other.fMortarBorderElementPresOrder;
      fMortarBorderElementFluxOrder = other.fMortarBorderElementFluxOrder;
      return *this;
    }

    bool operator==(const TNumerics &other) {
      // check for self-assignment
      if (&other == this) {
        return true;
      }
      bool gravitCheck = true;
      for (int i = 0; i < 3; i++) {
        if (fGravity[i] != other.fGravity[i]) {
          gravitCheck = false;
          break;
          ;
        }
      }

      return fDt == other.fDt &&
             fAnalysisType == other.fAnalysisType &&
             fFluxOrder == other.fFluxOrder &&
             fResTolDarcy == other.fResTolDarcy &&
             fResTolTransport == other.fResTolTransport &&
             fCorrTolDarcy == other.fCorrTolDarcy &&
             fCorrTolTransport == other.fCorrTolTransport &&
             fMaxIterDarcy == other.fMaxIterDarcy &&
             fMaxIterTransport == other.fMaxIterTransport &&
             fMaxIterSFI == other.fMaxIterSFI &&
             fTolSFI == other.fTolSFI &&
             fNSteps == other.fNSteps &&
             fFourApproxSpaces == other.fFourApproxSpaces &&
             fIsAxisymmetric == other.fIsAxisymmetric &&
             fIsLinearTrace == other.fIsLinearTrace &&
             fSpaceType == other.fSpaceType &&
             gravitCheck &&
             fNThreadsDarcy == other.fNThreadsDarcy &&
             fMortarBorderElementPresOrder == other.fMortarBorderElementPresOrder &&
             fMortarBorderElementFluxOrder == other.fMortarBorderElementFluxOrder;
    }

    void Write(TPZStream &buf, int withclassid) const { // ok
      buf.Write(&fDt);
      buf.Write(&fAnalysisType);
      buf.Write(&fFluxOrder);
      buf.Write(&fResTolDarcy);
      buf.Write(&fResTolTransport);
      buf.Write(&fCorrTolDarcy);
      buf.Write(&fMaxIterDarcy);
      buf.Write(&fMaxIterTransport);
      buf.Write(&fMaxIterSFI);
      buf.Write(&fTolSFI);
      buf.Write(&fNSteps);
      int temp = fFourApproxSpaces;
      buf.Write(&temp);
      temp = fIsAxisymmetric;
      buf.Write(&temp);
      temp = fIsLinearTrace;
      buf.Write(&temp);
      temp = fSpaceType;
      buf.Write(&temp);
      buf.Write(fGravity);
      buf.Write(fNThreadsDarcy);
    }

    void Read(TPZStream &buf, void *context) { // ok
      buf.Read(&fDt);
      buf.Read(&fAnalysisType);
      buf.Read(&fFluxOrder);
      buf.Read(&fResTolDarcy);
      buf.Read(&fResTolTransport);
      buf.Read(&fCorrTolDarcy);
      buf.Read(&fCorrTolTransport);
      buf.Read(&fMaxIterDarcy);
      buf.Read(&fMaxIterTransport);
      buf.Read(&fMaxIterSFI);
      buf.Read(&fTolSFI);
      buf.Read(&fNSteps);
      int temp;
      buf.Read(&temp);
      fFourApproxSpaces = temp;
      buf.Read(&temp);
      fIsAxisymmetric = temp;
      buf.Read(&temp);
      fIsLinearTrace = temp;
      buf.Read(&temp);
      fSpaceType = (MSpaceType)temp;
      buf.Read(&fNThreadsDarcy);
    }

    virtual int ClassId() const {
      return Hash("TSFProblemData::TNumerics");
    }

    void Print() const {
      std::cout << fDt << std::endl;
      std::cout << fAnalysisType << std::endl;
      std::cout << fFluxOrder << std::endl;
      std::cout << fResTolDarcy << std::endl;
      std::cout << fResTolTransport << std::endl;
      std::cout << fCorrTolDarcy << std::endl;
      std::cout << fCorrTolTransport << std::endl;
      std::cout << fMaxIterDarcy << std::endl;
      std::cout << fMaxIterTransport << std::endl;
      std::cout << fMaxIterSFI << std::endl;
      std::cout << fNSteps << std::endl;
      std::cout << fFourApproxSpaces << std::endl;
      std::cout << fIsAxisymmetric << std::endl;
      std::cout << fIsLinearTrace << std::endl;
      std::cout << fSpaceType << std::endl;
      std::cout << fNThreadsDarcy << std::endl;
    }
  };

  /**
   * @brief Class that stores the PostProcess information
   */
  class TPostProcess : public TSFSavable {
  public:
    /**
     * @brief Mixed operator vtk file name
     */
    std::string fFileNameDarcy;

    /**
     * @brief Transpor operator vtk file name
     */
    std::string fFileNameTransport;

    /**
     * @brief Contains scalar variables that will be postprocessed
     */
    TPZStack<std::string, 10> fScalnamesDarcy;

    /**
     * @brief Contains scalar variables that will be postprocessed
     */
    TPZStack<std::string, 10> fScalnamesTransport;

    /**
     * @brief Contains vector variables that will be postprocessed
     */
    TPZStack<std::string, 10> fVecnamesDarcy;

    /**
     * @brief Period of time post-processed data is printed
     */
    REAL fFileTimeStep;

    /**
     * @brief Frequency post-processed data is printed
     */
    int fPostProcessFrequency;

    /**
     * @brief Frequency in time steps for writing restart solution files (0 disables periodic save)
     */
    int fSaveSolutionFrequency;

    /**
     * @brief Contains the times at which post-processed data is printed
     */
    TPZStack<REAL, 100> fVecReportingTimes;

    /**
     * @brief Problem to be PostProcessed at initial time step. 0 - Both, 1 - Darcy, 2 - Transport
     */
    int fProblemTypeInit;

    /**
     * @brief Problem to be PostProcessed at remaining time steps. 0 - Both, 1 - Darcy, 2 - Transport
     */
    int fProblemType;

    /**
     * @brief Number of threads used for post-processing
     */
    int fNThreads;

    /**
     * @brief VTK resolution for post-processing
     */
    int fvtkResolution;

    /**
     * @brief Write the debugging dumps (mesh prints, AlgebraicTransport.txt) while building and solving
     */
    bool fPrintDebugFiles = true;

    /**
     * @brief Default constructor
     */
    TPostProcess() {
      fFileNameDarcy = "";
      fFileNameTransport = "";
      fScalnamesDarcy.Resize(0);
      fScalnamesDarcy.Resize(0);
      fScalnamesTransport.Resize(2);
      fScalnamesTransport.Push("Sw");
      fScalnamesTransport.Push("Sg");
      fFileTimeStep = 0.0;
      fPostProcessFrequency = 1;
      fSaveSolutionFrequency = 0;
      fVecReportingTimes.Resize(0);
      fProblemTypeInit = 0;
      fProblemType = 0;
      fNThreads = 0;
      fvtkResolution = 0;
      fPrintDebugFiles = true;
    }
    /**
     * @brief Destructor
     */
    ~TPostProcess() {
    }

    /**
     * @brief Copy constructor
     */
    TPostProcess(const TPostProcess &other) {
      fFileNameDarcy = other.fFileNameDarcy;
      fFileNameTransport = other.fFileNameTransport;
      fScalnamesDarcy = other.fScalnamesDarcy;
      fScalnamesDarcy = other.fScalnamesDarcy;
      fScalnamesTransport = other.fScalnamesTransport;
      fFileTimeStep = other.fFileTimeStep;
      fPostProcessFrequency = other.fPostProcessFrequency;
      fSaveSolutionFrequency = other.fSaveSolutionFrequency;
      fVecReportingTimes = other.fVecReportingTimes;
      fProblemTypeInit = other.fProblemTypeInit;
      fProblemType = other.fProblemType;
      fNThreads = other.fNThreads;
      fvtkResolution = other.fvtkResolution;
      fPrintDebugFiles = other.fPrintDebugFiles;
    }
    /**
     * @brief Copy assignment operator
     */
    TPostProcess &operator=(const TPostProcess &other) {
      // check for self-assignment
      if (&other == this) {
        return *this;
      }

      fFileNameDarcy = other.fFileNameDarcy;
      fFileNameTransport = other.fFileNameTransport;
      fVecnamesDarcy = other.fVecnamesDarcy;
      fScalnamesDarcy = other.fScalnamesDarcy;
      fScalnamesTransport = other.fScalnamesTransport;
      fFileTimeStep = other.fFileTimeStep;
      fPostProcessFrequency = other.fPostProcessFrequency;
      fSaveSolutionFrequency = other.fSaveSolutionFrequency;
      fVecReportingTimes = other.fVecReportingTimes;
      fProblemTypeInit = other.fProblemTypeInit;
      fProblemType = other.fProblemType;
      fNThreads = other.fNThreads;
      fvtkResolution = other.fvtkResolution;
      fPrintDebugFiles = other.fPrintDebugFiles;

      return *this;
    }

    bool operator==(const TPostProcess &other) {
      // check for self-assignment
      if (&other == this) {
        return true;
      }

      return fFileNameDarcy == other.fFileNameDarcy &&
             fFileNameTransport == other.fFileNameTransport &&
             fVecnamesDarcy == other.fVecnamesDarcy &&
             fScalnamesDarcy == other.fScalnamesDarcy &&
             fScalnamesTransport == other.fScalnamesTransport &&
             fFileTimeStep == other.fFileTimeStep &&
             fPostProcessFrequency == other.fPostProcessFrequency &&
             fSaveSolutionFrequency == other.fSaveSolutionFrequency &&
             fVecReportingTimes == other.fVecReportingTimes &&
             fProblemTypeInit == other.fProblemTypeInit &&
             fProblemType == other.fProblemType &&
             fNThreads == other.fNThreads &&
             fvtkResolution == other.fvtkResolution;
    }

    void Write(TPZStream &buf, int withclassid) const { // ok
      buf.Write(&fFileNameDarcy);
      buf.Write(&fFileNameTransport);
      buf.Write(fVecnamesDarcy);
      buf.Write(fScalnamesDarcy);
      buf.Write(fScalnamesTransport);
      buf.Write(&fFileTimeStep);
      buf.Write(&fPostProcessFrequency);
      buf.Write(&fSaveSolutionFrequency);
      buf.Write(fVecReportingTimes);
      buf.Write(&fProblemTypeInit);
      buf.Write(&fProblemType);
      buf.Write(&fNThreads);
      buf.Write(&fvtkResolution);
    }

    void Read(TPZStream &buf, void *context) { // ok
      buf.Read(&fFileNameDarcy);
      buf.Read(&fFileNameTransport);
      buf.Read(fVecnamesDarcy);
      buf.Read(fScalnamesDarcy);
      buf.Read(fScalnamesTransport);
      buf.Read(&fFileTimeStep);
      buf.Read(&fPostProcessFrequency);
      buf.Read(&fSaveSolutionFrequency);
      buf.Read(fVecReportingTimes);
      buf.Read(&fProblemTypeInit);
      buf.Read(&fProblemType);
      buf.Read(&fNThreads);
      buf.Read(&fvtkResolution);
    }

    virtual int ClassId() const {
      return Hash("TSFProblemData::TPostProcess");
    }

    void Print() const {
      std::cout << fFileNameDarcy << std::endl;
      std::cout << fFileNameTransport << std::endl;
      std::cout << fFileTimeStep << std::endl;
      std::cout << fPostProcessFrequency << std::endl;
      std::cout << fSaveSolutionFrequency << std::endl;
      std::cout << fVecReportingTimes << std::endl;
      std::cout << fProblemTypeInit << std::endl;
      std::cout << fProblemType << std::endl;
      std::cout << fNThreads << std::endl;
      std::cout << fvtkResolution << std::endl;
    }
  };

  TGeometry fTGeometry;
  TPetroPhysics fTPetroPhysics;
  TFluidProperties fTFluidProperties;
  TReservoirProperties fTReservoirProperties;
  TFilterCakeProperties fTFilterCakeProperties;
  TBoundaryConditions fTBoundaryConditions;
  TNumerics fTNumerics;
  TPostProcess fTPostProcess;
};
