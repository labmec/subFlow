#include "TPZFastCondensedElement.h"
#include "TPZHDivApproxCreator.h"
#include "TPZInterfaceEl.h"
#include "TPZMatInterfaceSingleSpace.h"
#include "TPZMultiphysicsCompMesh.h"
#include "TPZVTKGeoMesh.h"
#include "TSFMixedDarcy.h"
#include "TSFMatFilterCake.h"
#include "TSFMatFlowrateInterface.h"
#include "TSFProblemData.h"
#include "TSFTransportMaterial.h"
#include "TSFFilterCakeMemory.h"
#include "TPZNullMaterial.h"
#include "TPZNullMaterialCS.h"

class TSFApproxCreator : public TPZHDivApproxCreator {
public:
  TSFApproxCreator();

  TSFApproxCreator(TPZGeoMesh *gmesh);

  ~TSFApproxCreator();

  void SetProblemData(TSFProblemData *simData);

  TSFProblemData *GetProblemData();

  void ConfigureDarcySpace();

  void AddDarcyMaterials();

  /// Height y of the bottom of the topmost row of elements of dimension dim: the lowest node of the elements that touch
  /// the top of the mesh. Meaningful for meshes whose elements are aligned in horizontal rows.
  static REAL TopRowBottom(TPZGeoMesh *gmesh, int dim);

  /// Driver function. Will create the Darcy atomic meshes (HDiv, L2, and rigid bodies) and an associate multiphysics mesh.
  /// Also, it creates the auxiliary transport mesh to post-process the results.
  TPZMultiphysicsCompMesh *CreateApproximationSpace() override;

  void CondenseElements(TPZCompMesh *cmesh, char LagrangeLevelNotCondensed, bool keepmatrix = true);

  /// Creates auxiliary cmesh for transport. Mostly used to identify interfaces
  TPZCompMesh *BuildTransportCmesh();

  /// insert the necessary interface elements
  void CreateInterfaceElements();

  TPZCompMesh *GetTransportCmesh();

  void CreateMultiPhysicsMesh(TPZManVector<TPZCompMesh*,7>& meshvec, TPZMultiphysicsCompMesh*& cmeshmulti);

  void AddFilterCakeElements(TPZManVector<TPZCompMesh*,7>& meshvec, int lagmultilevel);

  /// Creates the mesh holding the unknown constant pressure of the flowrate (type 2) boundary condition.
  /// A pressure geometric element is created over each flowrate boundary element, and all of them share a single connect.
  /// Returns nullptr if there is no flowrate boundary condition.
  TPZCompMesh *CreateConstantPressureMesh(int lagLevel);

  /// Creates the interface elements between the flowrate boundary elements (left) and the constant pressure elements (right)
  void CreateFlowrateInterfaceElements(TPZMultiphysicsCompMesh *cmesh);

  TPZCompMesh *GetConstantPressureMesh();

protected:
  TSFProblemData *fSimData;

  TPZCompMesh *fTransportMesh;

  /// Mesh with the single connect of the constant pressure of the flowrate boundary condition
  TPZCompMesh *fConstantPressureMesh;

  /// Map of materials without memory
  std::set<int> fMaterialsWithMem;

  /// Map of materials with memory
  std::set<int> fMaterialsWithoutMem;
};