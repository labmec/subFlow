// map-dye
//
// Maps a dye-penetration image (black = dye, white = no dye) onto a piecewise constant (discontinuous, order 0)
// approximation space built on the mesh of a subFlow .json input file, and writes it to a VTK file.
//
// The image is a full cross-section of the cylindrical module:
//   - image width  <-> diameter of the module, x in [-Rout, Rout] (Rout = largest radius of the mesh)
//   - image height <-> height of the module,   z in [zmin, zmax]  (top row = zmax)
// Only one side of the image is used ("DyeSide": "right" (default) or "left"); the mesh coordinate x is the
// radius r. The value of each element is the radius-weighted average of the dye over the element,
//   d_e = int_e dye r dA / int_e r dA ,  dye = 1 - gray/255 (black -> 1, white -> 0).
// The dye volume (axisymmetric) is V = 2 pi sum_e d_e int_e r dA.
//
// Extra directives in the .json file:
//   "DyeFile": "dye-mask.png"      PNG image, path relative to INPUTDIR (required)
//   "DyeSide": "right"             side of the image that is mapped (optional)
//   "DyeVTKFile": "map-dye"        name of the VTK output, without extension (optional);
//                                  written as <input>-output/<name>.0.vtk
//
// Usage: map-dye [input.json]   (default Mapdye.json, read from INPUTDIR)

#include "TPZGmshReader.h"
#include "TPZNullMaterial.h"
#include "TPZVTKGenerator.h"
#include "TSFProblemData.h"
#include "pzcmesh.h"
#include "pzgeoel.h"
#include "pzgmesh.h"
#include "pzlog.h"

#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using json = nlohmann::json;

namespace {

/// Gray-scale image, row 0 at the top, values in [0, 255]
struct TGrayImage {
  int fWidth = 0, fHeight = 0;
  std::vector<double> fGray;
  double operator()(int row, int col) const { return fGray[static_cast<size_t>(row) * fWidth + col]; }
};

uint32_t ReadBE32(const unsigned char *p) { return (uint32_t(p[0]) << 24) | (uint32_t(p[1]) << 16) | (uint32_t(p[2]) << 8) | uint32_t(p[3]); }

/// Minimal PNG reader: non-interlaced, bit depth 8 or 16 (1/2/4 for palette and gray), all colour types.
/// Colour pixels are converted to gray (Rec. 601 luma); transparent pixels are composited on white.
TGrayImage ReadPNG(const std::string &filename) {
  std::ifstream in(filename, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + filename);
  std::vector<unsigned char> buf((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
  if (buf.size() < 8 || !std::equal(sig, sig + 8, buf.begin())) throw std::runtime_error(filename + " is not a PNG file");

  int width = 0, height = 0, depth = 0, ctype = 0, interlace = 0;
  std::vector<unsigned char> idat, palette;
  size_t pos = 8;
  while (pos + 12 <= buf.size()) {
    const uint32_t len = ReadBE32(&buf[pos]);
    const std::string type(reinterpret_cast<char *>(&buf[pos + 4]), 4);
    const unsigned char *data = &buf[pos + 8];
    if (pos + 12 + len > buf.size()) throw std::runtime_error("truncated PNG chunk in " + filename);
    if (type == "IHDR") {
      width = ReadBE32(data);
      height = ReadBE32(data + 4);
      depth = data[8];
      ctype = data[9];
      interlace = data[12];
    } else if (type == "PLTE") {
      palette.assign(data, data + len);
    } else if (type == "IDAT") {
      idat.insert(idat.end(), data, data + len);
    } else if (type == "IEND") {
      break;
    }
    pos += 12 + len;
  }
  if (interlace != 0) throw std::runtime_error("interlaced PNG not supported: " + filename);
  int channels = 0;
  switch (ctype) {
  case 0: channels = 1; break; // gray
  case 2: channels = 3; break; // RGB
  case 3: channels = 1; break; // palette
  case 4: channels = 2; break; // gray + alpha
  case 6: channels = 4; break; // RGBA
  default: throw std::runtime_error("unknown PNG colour type in " + filename);
  }
  const size_t bitsPerPixel = static_cast<size_t>(channels) * depth;
  const size_t stride = (bitsPerPixel * width + 7) / 8;
  const size_t bpp = std::max<size_t>(1, bitsPerPixel / 8); // filter byte distance

  // inflate
  std::vector<unsigned char> raw((stride + 1) * height);
  uLongf rawLen = raw.size();
  if (uncompress(raw.data(), &rawLen, idat.data(), idat.size()) != Z_OK || rawLen != raw.size())
    throw std::runtime_error("cannot decompress image data of " + filename);

  // undo the scanline filters
  std::vector<unsigned char> pix(stride * height);
  for (int y = 0; y < height; y++) {
    const unsigned char filter = raw[y * (stride + 1)];
    const unsigned char *src = &raw[y * (stride + 1) + 1];
    unsigned char *cur = &pix[y * stride];
    const unsigned char *prev = y ? &pix[(y - 1) * stride] : nullptr;
    for (size_t i = 0; i < stride; i++) {
      const int a = i >= bpp ? cur[i - bpp] : 0;
      const int b = prev ? prev[i] : 0;
      const int c = (prev && i >= bpp) ? prev[i - bpp] : 0;
      int pred = 0;
      switch (filter) {
      case 0: pred = 0; break;
      case 1: pred = a; break;
      case 2: pred = b; break;
      case 3: pred = (a + b) / 2; break;
      case 4: {
        const int p = a + b - c, pa = std::abs(p - a), pb = std::abs(p - b), pc = std::abs(p - c);
        pred = (pa <= pb && pa <= pc) ? a : (pb <= pc ? b : c);
        break;
      }
      default: throw std::runtime_error("bad PNG filter in " + filename);
      }
      cur[i] = static_cast<unsigned char>(src[i] + pred);
    }
  }

  // sample k of row y, scaled to [0, 255]
  const double maxval = depth == 16 ? 65535.0 : double((1 << depth) - 1);
  auto Sample = [&](int y, size_t k) -> double {
    const unsigned char *row = &pix[y * stride];
    if (depth == 16) return (row[2 * k] << 8 | row[2 * k + 1]) / maxval * 255.0;
    if (depth == 8) return row[k] / maxval * 255.0;
    const size_t bit = k * depth;
    const int v = (row[bit / 8] >> (8 - depth - bit % 8)) & ((1 << depth) - 1);
    return ctype == 3 ? v : v / maxval * 255.0; // palette index is not scaled
  };

  TGrayImage img;
  img.fWidth = width;
  img.fHeight = height;
  img.fGray.resize(static_cast<size_t>(width) * height);
  for (int y = 0; y < height; y++)
    for (int x = 0; x < width; x++) {
      double gray = 0.0, alpha = 255.0;
      const size_t k = static_cast<size_t>(x) * channels;
      switch (ctype) {
      case 0: gray = Sample(y, k); break;
      case 4: gray = Sample(y, k); alpha = Sample(y, k + 1); break;
      case 2:
      case 6:
        gray = 0.299 * Sample(y, k) + 0.587 * Sample(y, k + 1) + 0.114 * Sample(y, k + 2);
        if (ctype == 6) alpha = Sample(y, k + 3);
        break;
      case 3: {
        const int idx = static_cast<int>(Sample(y, k));
        if (3 * idx + 2 >= static_cast<int>(palette.size())) throw std::runtime_error("bad palette index in " + filename);
        gray = 0.299 * palette[3 * idx] + 0.587 * palette[3 * idx + 1] + 0.114 * palette[3 * idx + 2];
        break;
      }
      }
      img.fGray[static_cast<size_t>(y) * width + x] = gray * alpha / 255.0 + 255.0 * (1.0 - alpha / 255.0);
    }
  return img;
}

/// Geometry of the image in physical coordinates
struct TImageMap {
  const TGrayImage *fImage = nullptr;
  REAL fRout = 0.0, fZmin = 0.0, fZmax = 0.0;
  bool fRightSide = true;

  /// dye fraction at radius r and height z: 1 = black (dye), 0 = white
  REAL Dye(REAL r, REAL z) const {
    const REAL xs = fRightSide ? fRout + r : fRout - r; // distance from the left edge of the image
    int col = static_cast<int>(std::floor(xs / (2.0 * fRout) * fImage->fWidth));
    int row = static_cast<int>(std::floor((fZmax - z) / (fZmax - fZmin) * fImage->fHeight));
    col = std::clamp(col, 0, fImage->fWidth - 1);
    row = std::clamp(row, 0, fImage->fHeight - 1);
    return 1.0 - (*fImage)(row, col) / 255.0;
  }
  REAL PixelSize() const { return std::min(2.0 * fRout / fImage->fWidth, (fZmax - fZmin) / fImage->fHeight); }
};

/// int_e dye r dA and int_e r dA by the composite midpoint rule on n x n sub-cells of the master element,
/// with n chosen such that a sub-cell is about a quarter of a pixel
void IntegrateDye(TPZGeoEl *gel, const TImageMap &map, REAL &dyeIntegral, REAL &rIntegral) {
  REAL hmax = 0.0;
  for (int i = 0; i < gel->NCornerNodes(); i++)
    for (int j = i + 1; j < gel->NCornerNodes(); j++) {
      TPZManVector<REAL, 3> xi(3), xj(3);
      gel->NodePtr(i)->GetCoordinates(xi);
      gel->NodePtr(j)->GetCoordinates(xj);
      hmax = std::max(hmax, std::hypot(xi[0] - xj[0], xi[1] - xj[1]));
    }
  const int n = std::max(2, static_cast<int>(std::ceil(4.0 * hmax / map.PixelSize())));

  dyeIntegral = 0.0;
  rIntegral = 0.0;
  TPZManVector<REAL, 3> qsi(2), x(3);
  TPZFNMatrix<9, REAL> jac(2, 2), axes(2, 3), jacinv(2, 2);
  REAL detjac;
  auto Add = [&](REAL weight) {
    gel->X(qsi, x);
    gel->Jacobian(qsi, jac, axes, detjac, jacinv);
    const REAL w = weight * std::fabs(detjac) * x[0]; // x[0] is the radius
    rIntegral += w;
    dyeIntegral += w * map.Dye(x[0], x[1]);
  };

  switch (gel->Type()) {
  case EQuadrilateral: { // master element [-1,1]^2
    const REAL h = 2.0 / n;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        qsi[0] = -1.0 + (i + 0.5) * h;
        qsi[1] = -1.0 + (j + 0.5) * h;
        Add(h * h);
      }
    break;
  }
  case ETriangle: { // master element {xi, eta >= 0, xi + eta <= 1}, n^2 sub-triangles of area 1/(2 n^2)
    const REAL h = 1.0 / n, w = 0.5 * h * h;
    for (int i = 0; i < n; i++)
      for (int j = 0; i + j < n; j++) {
        qsi[0] = (i + 1.0 / 3.0) * h; // upright sub-triangle
        qsi[1] = (j + 1.0 / 3.0) * h;
        Add(w);
        if (i + j < n - 1) { // inverted sub-triangle
          qsi[0] = (i + 2.0 / 3.0) * h;
          qsi[1] = (j + 2.0 / 3.0) * h;
          Add(w);
        }
      }
    break;
  }
  default:
    std::cerr << "map-dye: element type " << gel->Type() << " not supported" << std::endl;
    DebugStop();
  }
}

} // namespace

int main(int argc, char *const argv[]) {
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG(std::string(INPUTDIR) + "/subFlow-log.cfg");
#endif
  const std::string inputFile = argc > 1 ? argv[1] : "Mapdye.json";
  TSFProblemData simData;
  simData.ReadJSONFile(inputFile);
  if (simData.fTGeometry.fDimension != 2) {
    std::cerr << "map-dye: only two-dimensional (axisymmetric) meshes are supported" << std::endl;
    return 1;
  }

  // dye directives
  std::ifstream file(std::string(INPUTDIR) + "/" + inputFile);
  json input = json::parse(file, nullptr, true, true);
  if (!input.contains("DyeFile")) {
    std::cerr << "map-dye: \"DyeFile\" missing in " << inputFile << std::endl;
    return 1;
  }
  const std::string dyeFile = input["DyeFile"];
  const std::string side = input.value("DyeSide", std::string("right"));
  if (side != "right" && side != "left") {
    std::cerr << "map-dye: \"DyeSide\" must be \"right\" or \"left\"" << std::endl;
    return 1;
  }
  const std::string vtkName = input.value("DyeVTKFile", std::string("map-dye"));

  TGrayImage image;
  try {
    image = ReadPNG(std::string(INPUTDIR) + "/" + dyeFile);
  } catch (std::exception &e) {
    std::cerr << "map-dye: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "Dye image " << dyeFile << ": " << image.fWidth << " x " << image.fHeight << " pixels, "
            << side << " side used" << std::endl;

  // geometric mesh
  TPZGeoMesh *gmesh = new TPZGeoMesh();
  {
    TPZGmshReader reader;
    reader.GeometricGmshMesh(std::string(INPUTDIR) + "/" + simData.fTGeometry.fGmshFile, gmesh);
  }
  std::set<int> matids;
  for (auto &dom : simData.fTGeometry.fDomainNameAndMatId) matids.insert(dom.second);

  // extent of the domain: image width = 2 Rout, image height = zmax - zmin
  TImageMap map;
  map.fImage = &image;
  map.fRightSide = side == "right";
  REAL rmin = 1.0e30, rmax = -1.0e30, zmin = 1.0e30, zmax = -1.0e30;
  for (TPZGeoEl *gel : gmesh->ElementVec()) {
    if (!gel || gel->Dimension() != 2 || !matids.count(gel->MaterialId())) continue;
    for (int i = 0; i < gel->NCornerNodes(); i++) {
      TPZManVector<REAL, 3> x(3);
      gel->NodePtr(i)->GetCoordinates(x);
      rmin = std::min(rmin, x[0]);
      rmax = std::max(rmax, x[0]);
      zmin = std::min(zmin, x[1]);
      zmax = std::max(zmax, x[1]);
    }
  }
  map.fRout = rmax;
  map.fZmin = zmin;
  map.fZmax = zmax;
  const REAL pixR = 2.0 * rmax / image.fWidth, pixZ = (zmax - zmin) / image.fHeight;
  std::cout << std::setprecision(6) << "Domain r in [" << rmin << ", " << rmax << "], z in [" << zmin << ", " << zmax
            << "]\nPixel size: " << pixR << " (horizontal) x " << pixZ << " (vertical)" << std::endl;
  if (std::fabs(pixR - pixZ) > 0.02 * std::max(pixR, pixZ))
    std::cout << "Warning: the image aspect ratio differs from diameter/height of the domain" << std::endl;

  // piecewise constant discontinuous space
  TPZCompMesh *cmesh = new TPZCompMesh(gmesh);
  cmesh->SetName("DyeMesh");
  cmesh->SetDimModel(2);
  cmesh->SetDefaultOrder(0);
  cmesh->SetAllCreateFunctionsDiscontinuous();
  for (int matid : matids) cmesh->InsertMaterialObject(new TPZNullMaterial<STATE>(matid, 2, 1));
  cmesh->AutoBuild(matids);

  // element values: radius-weighted average of the dye
  TPZFMatrix<STATE> &sol = cmesh->Solution();
  REAL dyeVolume = 0.0, totalVolume = 0.0;
  int64_t nel = 0;
  for (TPZCompEl *cel : cmesh->ElementVec()) {
    if (!cel || !cel->Reference() || cel->Reference()->Dimension() != 2) continue;
    REAL dyeInt, rInt;
    IntegrateDye(cel->Reference(), map, dyeInt, rInt);
    const REAL value = rInt > 0.0 ? dyeInt / rInt : 0.0;
    if (cel->NConnects() != 1 || cel->Connect(0).NShape() != 1) DebugStop();
    const int64_t seq = cel->Connect(0).SequenceNumber();
    sol(cmesh->Block().Position(seq), 0) = value;
    dyeVolume += 2.0 * M_PI * value * rInt;
    totalVolume += 2.0 * M_PI * rInt;
    nel++;
  }
  cmesh->LoadSolution(sol);

  std::cout << "Mapped " << nel << " elements" << std::endl;
  std::cout << std::setprecision(8) << "Dye volume (axisymmetric): " << dyeVolume << " m^3\n"
            << "Total volume of the module: " << totalVolume << " m^3\n"
            << "Dye volume fraction: " << dyeVolume / totalVolume << std::endl;

  // VTK output
  TPZStack<std::string, 10> scalnames;
  scalnames.Push("Dye");
  TPZVTKGenerator vtk(cmesh, scalnames, vtkName, 0, 2);
  vtk.Do();
  // TPZVTKGenerator appends the step number; ReadJSONFile moved us into the <input>-output directory
  std::cout << "Wrote " << (std::filesystem::current_path() / (vtkName + ".0.vtk")).string() << std::endl;

  delete cmesh;
  delete gmesh;
  return 0;
}
