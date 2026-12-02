#pragma once

#include "TPZMatBase.h"
#include "TPZMatCombinedSpaces.h"
#include "TPZMatInterfaceCombinedSpaces.h"
#include "TPZMaterialDataT.h"

/// Interface material between the elements of a flowrate (type 2) boundary condition and the element
/// holding the constant pressure of that boundary. The left element is the boundary element (normal flux)
/// and the right element is the constant pressure element (single connect shared by the whole boundary).
/// The coupling vector g = int(phi_u . n) and the prescribed flowrate Q are computed here.
class TSFMatFlowrateInterface : public TPZMatBase<STATE, TPZMatCombinedSpacesT<STATE>, TPZMatInterfaceCombinedSpaces<STATE>> {

  using TBase = TPZMatBase<STATE, TPZMatCombinedSpacesT<STATE>, TPZMatInterfaceCombinedSpaces<STATE>>;

public:
  /// @brief Default constructor
  TSFMatFlowrateInterface();

  /// @brief Constructor with material id and dimension
  TSFMatFlowrateInterface(int matid, int dimension);

  /// @brief Copy constructor
  TSFMatFlowrateInterface(const TSFMatFlowrateInterface &other) = default;

  /// @brief Destructor
  ~TSFMatFlowrateInterface() {}

  /// @brief Returns an unique class identifier
  [[nodiscard]] int ClassId() const override;

  /// @brief Returns the name of the material
  std::string Name() const override { return "TSFMatFlowrateInterface"; }

  /// @brief Creates a new material of the same type
  TPZMaterial *NewMaterial() const override { return new TSFMatFlowrateInterface(*this); }

  /// @brief Returns the dimension of the material
  int Dimension() const override { return fDimension; }

  /// @brief Returns the number of state variables associated with the material
  int NStateVariables() const override { return 1; }

  /// @brief Sets the prescribed flowrate and the measure (length in 2D, area in 3D) of the flowrate boundary
  void SetFlowrate(REAL flowrate, REAL boundaryMeasure) {
    fFlowrate = flowrate;
    fBoundaryMeasure = boundaryMeasure;
  }

  /// @brief Contribution of the interface between the flowrate boundary and the constant pressure
  void ContributeInterface(const TPZMaterialDataT<STATE> &data, const std::map<int, TPZMaterialDataT<STATE>> &dataleft, const std::map<int, TPZMaterialDataT<STATE>> &dataright, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) override;

  /// @brief Set the required data at each integration point
  void FillDataRequirementsInterface(TPZMaterialDataT<STATE> &data, std::map<int, TPZMaterialDataT<STATE>> &datavec_left, std::map<int, TPZMaterialDataT<STATE>> &datavec_right) override;

  // The methods below are not used by this material
  void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) override {}

  void ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc) override {}

  void Solution(const TPZVec<TPZMaterialDataT<STATE>> &datavec, int var, TPZVec<STATE> &sol) override {}

  void ContributeBCInterface(const TPZMaterialDataT<STATE> &data, const std::map<int, TPZMaterialDataT<STATE>> &dataleft, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc) override {}

  void SolutionInterface(const TPZMaterialDataT<STATE> &data, const std::map<int, TPZMaterialDataT<STATE>> &dataleftvec, const std::map<int, TPZMaterialDataT<STATE>> &datarightvec, int var, TPZVec<STATE> &Solout) override {}

  void SolutionInterface(const TPZMaterialDataT<STATE> &data, const std::map<int, TPZMaterialDataT<STATE>> &dataleftvec, const std::map<int, TPZMaterialDataT<STATE>> &datarightvec, int var, TPZVec<STATE> &Solout, TPZCompEl *left, TPZCompEl *right) override {}

protected:
  /// @brief Dimension of the interface
  int fDimension;

  /// @brief Prescribed flowrate (integrated flux) through the boundary. Negative for injection
  REAL fFlowrate;

  /// @brief Measure of the flowrate boundary, used to distribute the flowrate among the interface elements
  REAL fBoundaryMeasure;
};
