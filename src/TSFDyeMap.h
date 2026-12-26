#pragma once

#include "TSFProblemData.h"
#include "pzcmesh.h"
#include "pzgmesh.h"

#include <memory>
#include <string>
#include <vector>

/**
 * @brief Maps a dye-penetration image (black = dye, white = no dye) onto a piecewise constant (discontinuous,
 * order 0) approximation space built on the mesh of a subFlow .json input file.
 *
 * The image is a full cross-section of the cylindrical module:
 *   - image width  <-> diameter of the module, x in [-Rout, Rout] (Rout = largest radius of the mesh)
 *   - image height <-> height of the module,   z in [zmin, zmax]  (top row = zmax)
 * Only one side of the image is used; the mesh coordinate x is the radius r. The value of each element is the
 * radius-weighted average of the dye over the element,
 *   d_e = int_e dye r dA / int_e r dA ,  dye = 1 - gray/255 (black -> 1, white -> 0).
 * The dye volume (axisymmetric) is V = 2 pi sum_e d_e int_e r dA.
 *
 * Directives in the .json file:
 *   "DyeFile": "dye-mask.png"      PNG image, path relative to INPUTDIR (required)
 *   "DyeSide": "right"             side of the image that is mapped, "right" (default) or "left"
 *   "DyeVTKFile": "map-dye"        name of the VTK output of WriteVTK, without extension (optional)
 *
 * Errors in the input (missing directive, unreadable image, ...) are thrown as std::runtime_error.
 */
class TSFDyeMap {
public:
  /// Read the image and map it onto the mesh. simData must have been read from the same inputFile.
  TSFDyeMap(const std::string &inputFile, const TSFProblemData &simData);
  ~TSFDyeMap();
  TSFDyeMap(const TSFDyeMap &) = delete;
  TSFDyeMap &operator=(const TSFDyeMap &) = delete;

  /// Dye fraction in [0, 1] of each element, indexed by the geometric element index (0 outside the domain)
  const std::vector<REAL> &DyeFraction() const { return fDye; }

  /// Bulk volume occupied by the dye (axisymmetric, porosity not included)
  REAL DyeVolume() const { return fDyeVolume; }

  /// Volume of dyed fluid: the dye volume weighted with the porosity of each domain
  REAL DyePoreVolume() const { return fDyePoreVolume; }

  /// Bulk volume of the module (axisymmetric)
  REAL TotalVolume() const { return fTotalVolume; }

  /// Write the piecewise constant dye field to <DyeVTKFile>.0.vtk in the current directory
  void WriteVTK() const;

private:
  std::unique_ptr<TPZGeoMesh> fGMesh;
  std::unique_ptr<TPZCompMesh> fCMesh; // piecewise constant space; declared after (destroyed before) fGMesh
  std::string fVTKName;
  std::vector<REAL> fDye;
  REAL fDyeVolume = 0.0, fDyePoreVolume = 0.0, fTotalVolume = 0.0;
};
