#include "TSFApproxCreator.h"
#include "TPZNullMaterialCS.h"
#include "pzcompelwithmem.h"

TSFApproxCreator::TSFApproxCreator() : TPZHDivApproxCreator(), fSimData(nullptr), fTransportMesh(nullptr), fConstantPressureMesh(nullptr) {}

TSFApproxCreator::TSFApproxCreator(TPZGeoMesh *gmesh) : TPZHDivApproxCreator(gmesh), fSimData(nullptr), fTransportMesh(nullptr), fConstantPressureMesh(nullptr) {}

TSFApproxCreator::~TSFApproxCreator() {}

void TSFApproxCreator::SetProblemData(TSFProblemData *simData) {
  fSimData = simData;
}

TSFProblemData *TSFApproxCreator::GetProblemData() {
  return fSimData;
}

void TSFApproxCreator::ConfigureDarcySpace() {
  TPZHDivApproxCreator::SetProbType(ProblemType::EDarcy);
  TPZHDivApproxCreator::SetDefaultOrder(fSimData->fTNumerics.fFluxOrder);
  if (fSimData->fTNumerics.fFourApproxSpaces) {
    TPZHDivApproxCreator::SetRigidBodySpaces(true);
  }
  TPZHDivApproxCreator::SetShouldCondense(false); // the static condensation will be done inside this class, using TPZFastCondensedElements
  gSinglePointMemory = true;                      // this variable, declared in pzcompelwithmem.h, set a single memory value for a compel
}

REAL TSFApproxCreator::TopRowBottom(TPZGeoMesh *gmesh, int dim) {
  // lowest and highest corner node of an element
  auto Range = [](TPZGeoEl *gel) {
    std::pair<REAL, REAL> range(std::numeric_limits<REAL>::max(), std::numeric_limits<REAL>::lowest());
    for (int i = 0; i < gel->NCornerNodes(); i++) {
      const REAL y = gel->NodePtr(i)->Coord(1);
      range.first = std::min(range.first, y);
      range.second = std::max(range.second, y);
    }
    return range;
  };
  auto IsDomain = [dim](TPZGeoEl *gel) { return gel && gel->Dimension() == dim && !gel->HasSubElement(); };
  REAL top = std::numeric_limits<REAL>::lowest();
  for (TPZGeoEl *gel : gmesh->ElementVec())
    if (IsDomain(gel)) top = std::max(top, Range(gel).second);
  REAL bottom = top;
  for (TPZGeoEl *gel : gmesh->ElementVec()) {
    if (!IsDomain(gel)) continue;
    const std::pair<REAL, REAL> range = Range(gel);
    if (top - range.second < 1.0e-6 * (range.second - range.first)) bottom = std::min(bottom, range.first);
  }
  return bottom;
}

void TSFApproxCreator::AddDarcyMaterials() {
  // Add materials to the HDivApproxCreator
  int dim = fSimData->fTGeometry.fDimension;
  {
    auto &varK = fSimData->fTReservoirProperties.fVariablePermeability;
    if (varK.fHasTopRow) varK.fTopRowY = TopRowBottom(fGeoMesh, dim);
  }
  TSFMixedDarcy *matDarcy = nullptr;

  std::map<std::string, int> &domainNameAndMatId = fSimData->fTGeometry.fDomainNameAndMatId;
  for (const auto &domainPair : domainNameAndMatId) {
    std::string name = domainPair.first;
    int matId = domainPair.second;
    matDarcy = new TSFMixedDarcy(matId, dim);
    matDarcy->SetAxisymmetry(fSimData->fTNumerics.fIsAxisymmetric);
    REAL permeability = fSimData->fTReservoirProperties.fPorosityAndPermeability[matId].second;
    matDarcy->SetConstantPermeability(permeability);
    // the reservoir's y-dependent permeability, when given, is used by every Darcy material
    if (fSimData->fTReservoirProperties.fVariablePermeability.fIsVariable) {
      const TSFProblemData::TReservoirProperties::TVariablePermeability varK =
          fSimData->fTReservoirProperties.fVariablePermeability; // captured by value
      PermeabilityFunctionType kfunc = [varK](const TPZVec<REAL> &x) -> STATE {
        return varK.Evaluate(x);
      };
      matDarcy->SetPermeabilityFunction(kfunc);
    }
    matDarcy->SetFourSpaces(fSimData->fTNumerics.fFourApproxSpaces);
    TPZFNMatrix<3, REAL> gravity(3, 1);
    for (int i = 0; i < 3; i++) {
      gravity(i, 0) = fSimData->fTNumerics.fGravity[i];
    }
    matDarcy->SetGravity(gravity);
    TPZHDivApproxCreator::InsertMaterialObject(matDarcy);
    fMaterialsWithoutMem.insert(matId);
  }

  std::map<int, std::pair<int, REAL>> &BCDarcyMatIdToTypeValue = fSimData->fTBoundaryConditions.fBCDarcyMatIdToTypeValue;
  std::map<int, std::pair<int, ForcingFunctionBCType<REAL>>> &BCDarcyMatIdToFunctionId = fSimData->fTBoundaryConditions.fBCDarcyMatIdToFunctionId;
  for (const auto &bcPair : BCDarcyMatIdToTypeValue) {
    int bcMatId = bcPair.first;
    int bcType = bcPair.second.first;
    REAL bcValue = bcPair.second.second;
    TPZManVector<REAL, 1> val2(1, bcValue); // Part that goes to the RHS vector
    TPZFMatrix<REAL> val1(1, 1, 0.);        // Part that goes to the Stiffnes matrix
    TPZBndCondT<REAL> *bcond = matDarcy->CreateBC(matDarcy, bcMatId, bcType, val1, val2);
    int functionID = BCDarcyMatIdToFunctionId[bcMatId].first;
    if (functionID != 0) {
      auto functionBC = BCDarcyMatIdToFunctionId[bcMatId].second;
      bcond->SetForcingFunctionBC(functionBC, 2);
    }
    fMaterialsWithoutMem.insert(bcMatId);
    TPZHDivApproxCreator::InsertMaterialObject(bcond);
  }

  std::map<std::string, int> &cakeNameAndMatId = fSimData->fTFilterCakeProperties.fCakeNameAndMatId;
  for (const auto &cakePair : cakeNameAndMatId) {
    std::string name = cakePair.first;
    int matId = cakePair.second;
    TSFMatFilterCake<TSFFilterCakeMemory> *matFilterCake = new TSFMatFilterCake<TSFFilterCakeMemory>(matId, dim-1, fSimData);
    TPZHDivApproxCreator::InsertMaterialObject(matFilterCake);
    fMaterialsWithMem.insert(matId);
  }
}

TPZMultiphysicsCompMesh *TSFApproxCreator::CreateApproximationSpace() {
  int lagmultilevel = 1;
  int numDarcyMeshes = TPZHDivApproxCreator::NumMeshes();
  TPZManVector<TPZCompMesh *, 7> meshvec(numDarcyMeshes);
  TPZHDivApproxCreator::CreateAtomicMeshes(meshvec, lagmultilevel); // This method increments the lagmultilevel
  AddFilterCakeElements(meshvec,lagmultilevel);
  const int lagLevelNotCondensed = lagmultilevel - 1;
  fConstantPressureMesh = CreateConstantPressureMesh(lagmultilevel);
  if (fConstantPressureMesh) {
    lagmultilevel++;
    int64_t nmeshes = meshvec.size();
    meshvec.Resize(nmeshes + 1);
    meshvec[nmeshes] = fConstantPressureMesh;
    if (fSimData->fTPostProcess.fPrintDebugFiles) {
      std::ofstream out("constantpressuremesh.txt");
      fConstantPressureMesh->Print(out);
    }
  }
  if (fSimData->fTPostProcess.fPrintDebugFiles) {
    std::ofstream out1("hdivmesh.txt");
    meshvec[0]->ComputeNodElCon();
    meshvec[0]->Print(out1);
  }
  TPZMultiphysicsCompMesh *cmesh = nullptr;
  CreateMultiPhysicsMesh(meshvec, cmesh);
  if (fConstantPressureMesh) {
    CreateFlowrateInterfaceElements(cmesh);
  }
  cmesh->SetName("DarcyMultiPhysicsMesh");
  if (fSimData->fTPostProcess.fPrintDebugFiles) {
    std::ofstream out1("multiphysicsmesh.txt");
    cmesh->ComputeNodElCon();
    cmesh->Print(out1);
  }
  CondenseElements(cmesh, lagLevelNotCondensed, true);

  return cmesh;
}

void TSFApproxCreator::CondenseElements(TPZCompMesh *cmesh, char LagrangeLevelNotCondensed, bool keepmatrix) {
  int64_t nel = cmesh->NElements();
  for (int64_t el = 0; el < nel; el++) {
    TPZCompEl *cel = cmesh->Element(el);
    if (!cel) continue;

    int nc = cel->NConnects();
    if (LagrangeLevelNotCondensed >= 0) {
      for (int ic = 0; ic < nc; ic++) {
        TPZConnect &c = cel->Connect(ic);
        auto laglevel = c.LagrangeMultiplier();
        auto nelcon = c.NElConnected();
        if ((laglevel >= LagrangeLevelNotCondensed && nelcon == 1)) {
          c.IncrementElConnected();
        }
      }
    }
    int ic;
    for (ic = 0; ic < nc; ic++) {
      TPZConnect &c = cel->Connect(ic);
      if (c.HasDependency() || c.NElConnected() > 1) { // if the el has dependency or if it is a boundary
        continue;
      }
      break;
    }

    bool cancondense = (ic != (nc));
    if (cancondense) {
      TPZGeoEl *gel = cel->Reference();
      TPZFastCondensedElement *cond = new TPZFastCondensedElement(cel, keepmatrix);
      cond->SetLambda(1.0);
    }
  }

  cmesh->CleanUpUnconnectedNodes();
}

TPZCompMesh *TSFApproxCreator::BuildTransportCmesh() {
  int dimension = fSimData->fTGeometry.fDimension;

  fTransportMesh = new TPZCompMesh(TPZHDivApproxCreator::fGeoMesh);
  fTransportMesh->SetName("TransportMesh");
  fTransportMesh->SetDimModel(dimension);
  fTransportMesh->SetDefaultOrder(0);
  fTransportMesh->SetAllCreateFunctionsDiscontinuous();

  // Insert materials
  TSFTransportMaterial *matTransport = nullptr;
  std::map<std::string, int> &domainNameAndMatId = fSimData->fTGeometry.fDomainNameAndMatId;
  for (const auto &domainPair : domainNameAndMatId) {
    std::string name = domainPair.first;
    int matId = domainPair.second;
    matTransport = new TSFTransportMaterial(matId, dimension);
    fTransportMesh->InsertMaterialObject(matTransport);
  }

  // Insert boundary conditions
  std::map<int, std::pair<int, REAL>> &BCTransportMatIdToTypeValue = fSimData->fTBoundaryConditions.fBCTransportMatIdToTypeValue;
  for (const auto &bcPair : BCTransportMatIdToTypeValue) {
    int bcMatId = bcPair.first;
    int bcType = bcPair.second.first;
    REAL bcValue = bcPair.second.second;
    TPZManVector<REAL, 1> val2(1, bcValue); // Part that goes to the RHS vector
    TPZFMatrix<REAL> val1(1, 1, 0.);        // Part that goes to the Stiffnes matrix
    TPZBndCondT<REAL> *bcond = matTransport->CreateBC(matTransport, bcMatId, bcType, val1, val2);
    fTransportMesh->InsertMaterialObject(bcond);
  }

  // Insert interface
  int interfaceMatId = fSimData->fTGeometry.fInterface_material_id;
  TSFTransportMaterial *matInterface = new TSFTransportMaterial(interfaceMatId, dimension - 1);
  fTransportMesh->InsertMaterialObject(matInterface);

  fTransportMesh->AutoBuild();
  fTransportMesh->LoadReferences();

  CreateInterfaceElements();

  auto GetMaterialIds = [this](int dim, std::set<int> &matids, std::set<int> &bcmatids) {
    TPZGeoMesh *gmesh = TPZHDivApproxCreator::fGeoMesh;
    if (dim == gmesh->Dimension()) {
      std::map<std::string, int> &DomainDimNameAndPhysicalTag = fSimData->fTGeometry.fDomainNameAndMatId;
      for (auto chunk : DomainDimNameAndPhysicalTag) {
        matids.insert(chunk.second);
      }

      for (auto &chunk : fSimData->fTBoundaryConditions.fBCDarcyMatIdToTypeValue) {
        int bc_id = chunk.first;
        bcmatids.insert(bc_id);
      }
    }
  };

  auto findNeighElementbyMatId = [](TPZGeoElSide &gelside, std::vector<TPZGeoElSide> &neihside, std::set<int> VolMatIds) {
    int verif = 0;
    TPZGeoElSide NeihSideAux = gelside.Neighbour();
    while (gelside != NeihSideAux) {
      for (auto Mat_id : VolMatIds) {
        if (NeihSideAux.Element()->MaterialId() == Mat_id) {
          neihside.push_back(NeihSideAux);
          verif = 1;
          break;
        }
      }
      NeihSideAux = NeihSideAux.Neighbour();
    }
  };

  auto CreateElementInterfaces = [this, &GetMaterialIds, &findNeighElementbyMatId](TPZGeoEl *gel) {
    const int domaindim = TPZHDivApproxCreator::fGeoMesh->Dimension();
    int dimension = gel->Dimension();
    int nsides = gel->NSides();
    int ncoord = gel->NCornerNodes();
    int transport_matid = fSimData->fTGeometry.fInterface_material_id;

    int val = 0;
    if (dimension == 3) {
      val = gel->NSides(1);
    }
    std::set<int> VolMatIds;
    std::set<int> Boundaries;
    GetMaterialIds(dimension, VolMatIds, Boundaries);

    std::set<int> FracMatID;
    std::set<int> fracbcs;
    GetMaterialIds(dimension - 1, FracMatID, fracbcs);

    for (int iside = ncoord + val; iside < nsides - 1; iside++) {
      TPZGeoElSide gelside(gel, iside);
      std::vector<TPZGeoElSide> gelneigVec;
      // Volumetric Elements
      TPZCompElSide celside_l = gelside.Reference();
      findNeighElementbyMatId(gelside, gelneigVec, VolMatIds);
      if (gelneigVec.size() == 1) {
        TPZGeoElSide gelneig = gelneigVec[0];
        std::vector<TPZGeoElSide> gelfracVec;
        if (gel->Id() < gelneig.Element()->Id()) {
          TPZCompElSide celside_r = gelneig.Reference();
          TPZGeoElBC gbc(gelside, transport_matid);
          TPZInterfaceElement *mp_interface_el = new TPZInterfaceElement(*fTransportMesh, gbc.CreatedElement(), celside_l, celside_r);
        }
      } else if (gelneigVec.size() == 0) { // BoundaryElements
        findNeighElementbyMatId(gelside, gelneigVec, Boundaries);
        if (gelneigVec.size() != 1)
          DebugStop(); // if has no volume neighbors, it HAS to have a bc neighbor
        TPZGeoElSide gelneig = gelneigVec[0];
        TPZCompElSide celside_r = gelneig.Reference();
        int matId = gelneig.Element()->MaterialId();
        TPZGeoElBC gbc(gelside, matId);
        TPZInterfaceElement *mp_interface_el = new TPZInterfaceElement(*fTransportMesh, gbc.CreatedElement(), celside_l, celside_r);
      } else
        DebugStop(); // Can only have one or zero volume neighbor
    }
  };

  // for (TPZCompEl *cel : fTransportMesh->ElementVec()) {
  //   if (!cel) {
  //     continue;
  //   }
  //   TPZGeoEl *gel = cel->Reference();
  //   CreateElementInterfaces(gel);
  // }
  return fTransportMesh;
}

void TSFApproxCreator::CreateInterfaceElements() {
  TPZGeoMesh *gmesh = TPZHDivApproxCreator::fGeoMesh;
  int dim = gmesh->Dimension();
  int64_t nel = gmesh->NElements();
  int interfaceMatId = fSimData->fTGeometry.fInterface_material_id;

  std::map<int, std::pair<int, REAL>> &BCTransportMatIdToTypeValue = fSimData->fTBoundaryConditions.fBCTransportMatIdToTypeValue;
  std::set<int> bcMatIds;
  for (const auto &bcPair : BCTransportMatIdToTypeValue) {
    int bcMatId = bcPair.first;
    bcMatIds.insert(bcMatId);
  }

  // Interface Element between boundary and domain elements
  for (auto const &BcMatID : bcMatIds) {
    for (int64_t el = 0; el < nel; el++) {
      int meshDim = gmesh->Dimension();

      TPZGeoEl *geoEl = gmesh->Element(el);
      int matID = geoEl->MaterialId();

      if (matID != BcMatID) continue;

      int nSides = geoEl->NSides();
      TPZGeoElSide geoElSide(geoEl, nSides - 1);
      TPZCompElSide compElSide = geoElSide.Reference();

      TPZStack<TPZGeoElSide> neighbourSet;
      geoElSide.AllNeighbours(neighbourSet);

      int64_t nneighs = neighbourSet.size();

      for (int stack_i = 0; stack_i < nneighs; stack_i++) {
        TPZGeoElSide neighbour = neighbourSet[stack_i];
        int neighMatID = neighbour.Element()->MaterialId();
        TPZCompElSide compElNeigh = neighbour.Reference();

        int64_t neighIndex = neighbour.Element()->Index();

        if (neighbour.Element()->Dimension() != meshDim) continue;

        if (neighbour.Element()->HasSubElement())
          DebugStop();

        TPZGeoElBC gbc(neighbour, BcMatID);
        TPZInterfaceElement *mp_interface_el = new TPZInterfaceElement(*fTransportMesh, gbc.CreatedElement(), compElNeigh, compElSide);
      }
    }
  }

  // Interface Element between domain neighbour elements
  for (int64_t el = 0; el < nel; el++) {
    TPZGeoEl *geoEl = gmesh->Element(el);

    if (!geoEl) continue;
    if (geoEl->HasSubElement()) continue;
    if (geoEl->Dimension() != dim) continue;

    int nside = geoEl->NSides();

    for (int side = 0; side < nside - 1; side++) {
      if (geoEl->SideDimension(side) != dim - 1) continue;

      TPZGeoElSide geoElSide(geoEl, side);
      TPZCompElSide compElSide = geoElSide.Reference();
      TPZGeoElSide neighbour = geoElSide.Neighbour();

      TPZStack<TPZGeoElSide> neighbourSet;
      neighbour.AllNeighbours(neighbourSet);
      bool hasInterface = false;
      for (auto const &neigh : neighbourSet) {
        if (neigh.Element()->MaterialId() == interfaceMatId) {
          hasInterface = true;
          break;
        }
      }
      if (hasInterface) continue;
      if (neighbour == geoElSide) continue;
      if (neighbour.Element()->HasSubElement()) continue;

      while (neighbour != geoElSide) {
        if (neighbour.Element()->MaterialId() == interfaceMatId) {
          break;
        } else if (neighbour.Element()->Dimension() == gmesh->Dimension()) {
          TPZGeoElBC gbc(geoElSide, interfaceMatId);
          TPZCompElSide compElNeigh = neighbour.Reference();
          TPZInterfaceElement *mp_interface_el = new TPZInterfaceElement(*fTransportMesh, gbc.CreatedElement(), compElSide, compElNeigh);
          break;
        }
        neighbour = neighbour.Neighbour();
      }
    }
  }

  gmesh->BuildConnectivity();
}

TPZCompMesh *TSFApproxCreator::GetTransportCmesh() {
  return fTransportMesh;
}

void TSFApproxCreator::CreateMultiPhysicsMesh(TPZManVector<TPZCompMesh *, 7> &meshvec, TPZMultiphysicsCompMesh *&cmeshmulti) {
  int dim = fGeoMesh->Dimension();
  cmeshmulti = new TPZMultiphysicsCompMesh(fGeoMesh);
  cmeshmulti->SetDefaultOrder(fDefaultPOrder);
  cmeshmulti->SetDimModel(dim);

  int nstate = 0;
  for (std::pair<int, TPZMaterial *> matpair : fMaterialVec) {
    TPZMaterial *mat = matpair.second;
    TPZBndCondT<STATE> *bnd = dynamic_cast<TPZBndCondT<STATE> *>(mat);
    if (!bnd) {
      nstate = mat->NStateVariables();
      cmeshmulti->InsertMaterialObject(mat);
    } else {
      cmeshmulti->InsertMaterialObject(bnd);
    }
  }

  if (nstate < 1) DebugStop();

  if (fConstantPressureMesh) {
    auto *nullmatPressure = new TPZNullMaterialCS<>(fSimData->fTGeometry.fPressure_material_id, dim - 1, 1);
    cmeshmulti->InsertMaterialObject(nullmatPressure);
  }

  if (fHybridType != HybridizationType::ENone) {
    auto *nullmatWrap = new TPZNullMaterialCS<>(fHybridizationData.fWrapMatId, dim - 1, nstate);
    cmeshmulti->InsertMaterialObject(nullmatWrap);

    auto *nullmatLag = new TPZNullMaterialCS<>(fHybridizationData.fLagrangeMatId, dim - 1, nstate);
    cmeshmulti->InsertMaterialObject(nullmatLag);
  }

  TPZManVector<int> active(meshvec.size(), 1);
  cmeshmulti->ApproxSpace().Style() = TPZCreateApproximationSpace::EMultiphysics;
  cmeshmulti->BuildMultiphysicsSpaceWithMemory(active, meshvec, fMaterialsWithMem, fMaterialsWithoutMem);

  if (fHybridType != HybridizationType::ENone) {
    InsertInterfaceMaterialObjects(cmeshmulti);
    AddInterfaceComputationalElements(cmeshmulti);
  }
}

void TSFApproxCreator::AddFilterCakeElements(TPZManVector<TPZCompMesh*,7>& meshvec, int lagmultilevel) {

  //Adding the filter cake materials to the flux mesh
  TPZCompMesh* cmesh = meshvec[0];
  cmesh->LoadReferences();
  int dim = fSimData->fTGeometry.fDimension;
  std::map<std::string, int> &cakeNameAndMatId = fSimData->fTFilterCakeProperties.fCakeNameAndMatId;
  for (const auto &cakePair : cakeNameAndMatId) {
    std::string name = cakePair.first;
    int matId = cakePair.second;
    TPZNullMaterial<STATE> *nullmat = new TPZNullMaterial<>(matId,dim-1);
    // TSFMatFilterCake<TSFFilterCakeMemory> *matFilterCake = new TSFMatFilterCake<TSFFilterCakeMemory>(matId, dim-1, fSimData);
    cmesh->InsertMaterialObject(nullmat);
  }
  cmesh->SetAllCreateFunctionsHDiv();
  cmesh->AutoBuild(fMaterialsWithMem);
}

TPZCompMesh *TSFApproxCreator::CreateConstantPressureMesh(int lagLevel) {
  // Find the flowrate boundary condition. Only one is supported, since the mesh has a single connect
  int flowrateMatId = -1;
  for (const auto &bcPair : fSimData->fTBoundaryConditions.fBCDarcyMatIdToTypeValue) {
    if (bcPair.second.first != 2) continue;
    if (flowrateMatId != -1) DebugStop();
    flowrateMatId = bcPair.first;
  }
  if (flowrateMatId == -1) return nullptr;

  // Pressure geometric elements over the flowrate boundary elements, as their neighbours
  const int pressureMatId = fSimData->fTGeometry.fPressure_material_id;
  int64_t nel = fGeoMesh->NElements();
  for (int64_t el = 0; el < nel; el++) {
    TPZGeoEl *gel = fGeoMesh->Element(el);
    if (!gel) continue;
    if (gel->MaterialId() == pressureMatId) DebugStop(); // the pressure elements must be created only once
    if (gel->MaterialId() != flowrateMatId) continue;
    TPZGeoElSide gelside(gel, gel->NSides() - 1);
    TPZGeoElBC(gelside, pressureMatId);
  }

  int dim = fGeoMesh->Dimension();
  TPZCompMesh *cmesh = new TPZCompMesh(fGeoMesh);
  cmesh->SetName("ConstantPressure");
  cmesh->SetDefaultOrder(0);
  cmesh->SetDimModel(dim - 1); // discontinuous elements only create their own connect if their dimension is the mesh dimension
  TPZNullMaterial<STATE> *nullmat = new TPZNullMaterial<STATE>(pressureMatId, dim - 1, 1);
  cmesh->InsertMaterialObject(nullmat);
  cmesh->SetAllCreateFunctionsDiscontinuous();
  fGeoMesh->ResetReference();
  std::set<int> matids = {pressureMatId};
  cmesh->AutoBuild(matids);
  fGeoMesh->ResetReference();

  // All the pressure elements share the connect of the first one
  if (cmesh->NElements() == 0) DebugStop();
  int64_t conIndex = cmesh->Element(0)->ConnectIndex(0);
  for (int64_t el = 0; el < cmesh->NElements(); el++) {
    TPZCompEl *cel = cmesh->Element(el);
    if (cel->NConnects() != 1) DebugStop();
    cel->SetConnectIndex(0, conIndex);
  }
  // the unused connects are freed (they remain in the connect vector without a sequence number)
  cmesh->CleanUpUnconnectedNodes();
  cmesh->ExpandSolution();

  if (cmesh->NEquations() != 1) DebugStop();
  // The pressure is a Lagrange multiplier of the flowrate constraint and must be numbered after the fluxes
  cmesh->ConnectVec()[conIndex].SetLagrangeMultiplier(lagLevel);
  fMaterialsWithoutMem.insert(pressureMatId);

  return cmesh;
}

void TSFApproxCreator::CreateFlowrateInterfaceElements(TPZMultiphysicsCompMesh *cmesh) {
  const int pressureMatId = fSimData->fTGeometry.fPressure_material_id;
  const int interfaceMatId = fSimData->fTGeometry.fFlowrate_Interface_material_id;
  int dim = fGeoMesh->Dimension();
  TSFMatFlowrateInterface *matInterface = new TSFMatFlowrateInterface(interfaceMatId, dim - 1);
  cmesh->InsertMaterialObject(matInterface);

  fGeoMesh->ResetReference();
  cmesh->LoadReferences();
  int flowrateMatId = -1;
  REAL flowrateBoundaryMeasure = 0.0;
  int64_t nel = fGeoMesh->NElements();
  for (int64_t el = 0; el < nel; el++) {
    TPZGeoEl *pressuregel = fGeoMesh->Element(el);
    if (!pressuregel || pressuregel->MaterialId() != pressureMatId) continue;
    int side = pressuregel->NSides() - 1;
    TPZGeoElSide pressureside(pressuregel, side);

    // the flowrate boundary element is the neighbour of the pressure element with a type 2 boundary condition
    TPZGeoElSide bcside;
    for (TPZGeoElSide neigh = pressureside.Neighbour(); neigh != pressureside; neigh++) {
      int neighMatId = neigh.Element()->MaterialId();
      auto it = fSimData->fTBoundaryConditions.fBCDarcyMatIdToTypeValue.find(neighMatId);
      if (it != fSimData->fTBoundaryConditions.fBCDarcyMatIdToTypeValue.end() && it->second.first == 2) {
        bcside = neigh;
        break;
      }
    }
    if (!bcside.Element()) DebugStop();
    flowrateMatId = bcside.Element()->MaterialId();
    flowrateBoundaryMeasure += bcside.Element()->Volume(); // length of the boundary element (area in 3D)

    TPZCompEl *bccel = bcside.Element()->Reference();
    TPZCompEl *pressurecel = pressuregel->Reference();
    if (!bccel || !pressurecel) DebugStop();
    TPZCompElSide leftcelside(bccel, bcside.Side());
    TPZCompElSide rightcelside(pressurecel, side);

    TPZGeoElBC interfacegelbc(pressureside, interfaceMatId);
    new TPZMultiphysicsInterfaceElement(*cmesh, interfacegelbc.CreatedElement(), leftcelside, rightcelside);
  }
  if (flowrateMatId == -1) DebugStop();

  const REAL flowrate = fSimData->fTBoundaryConditions.fBCDarcyMatIdToTypeValue[flowrateMatId].second;
  matInterface->SetFlowrate(flowrate, flowrateBoundaryMeasure);
  std::cout << "Flowrate boundary condition: matid " << flowrateMatId << ", Q = " << flowrate << ", boundary measure = " << flowrateBoundaryMeasure << std::endl;
}

TPZCompMesh *TSFApproxCreator::GetConstantPressureMesh() {
  return fConstantPressureMesh;
}
