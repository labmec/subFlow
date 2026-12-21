"""Convert the dye-penetration sketch (dye-sketch.png) into a binary image
in the physical coordinates of the module of AdjustPermeability.geo.

Output: dye-mask.png, 1 pixel = 1 mm, 670 x 800 px
  columns: signed radius x in [-0.335, 0.335] m (left side = Q2, right = Q4)
  rows   : z from 0.8 m (top row) to 0 m (bottom row)
  black (0)   = dye penetrated
  white (255) = no dye, and the central core |x| < 0.0325 m

Assumptions on the sketch geometry (pixels of dye-sketch.png):
  - pipe axis at x = 371; the pipe (incl. its outline) is mapped to the core
    radius 0.0325 m, with the core edge where the dye starts (|dx| = 16 px)
  - outer radius 0.335 m = inner edge of the picture frame (x = 3 and x = 741)
  - top dashed line (y = 32) -> z = 0.8 m, bottom dashed line (y = 456) -> z = 0
"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage

src = sys.argv[1] if len(sys.argv) > 1 else "dye-sketch.png"
dst = sys.argv[2] if len(sys.argv) > 2 else "dye-mask.png"

R_CORE, R_OUT, HEIGHT = 0.0325, 0.335, 0.8
X_AXIS, HW_PX = 371.0, 16.0
X_LEFT, X_RIGHT = 3.0, 741.0
Y_TOP, Y_BOT = 32.0, 456.0
RES = 0.001  # m per output pixel

im = np.asarray(Image.open(src).convert("RGB")).astype(int)
R, G, B = im[..., 0], im[..., 1], im[..., 2]

# dye = blue (both dye over sand (104,105,254) and dye over water (39,148,253));
# sand is lavender (180,143,255), pipe is (68,114,195) or grey
dye = (B > 200) & (R < 150) & (B - R > 90)
# remove pipe region and small blobs (arrows, outlines)
dye[:, int(X_AXIS - HW_PX) + 1:int(X_AXIS + HW_PX)] = False
lab, n = ndimage.label(dye)
sizes = ndimage.sum(dye, lab, range(1, n + 1))
dye = np.isin(lab, 1 + np.flatnonzero(sizes > 2000))
dye = ndimage.binary_closing(dye, iterations=2)
dye = ndimage.binary_fill_holes(dye)

nx, nz = int(round(2 * R_OUT / RES)), int(round(HEIGHT / RES))
x = -R_OUT + (np.arange(nx) + 0.5) * RES          # signed radius
z = HEIGHT - (np.arange(nz) + 0.5) * RES
r = np.abs(x)

# radial map: r in [R_CORE, R_OUT] -> |dx| in [HW_PX, edge distance], per side
edge = np.where(x < 0, X_AXIS - X_LEFT, X_RIGHT - X_AXIS)
dx = HW_PX + (r - R_CORE) / (R_OUT - R_CORE) * (edge - HW_PX)
px = X_AXIS + np.sign(x) * dx
py = Y_TOP + (HEIGHT - z) / HEIGHT * (Y_BOT - Y_TOP)

PX, PY = np.meshgrid(px, py)
val = ndimage.map_coordinates(dye.astype(float), [PY, PX], order=1, mode="nearest")
out = np.where(val >= 0.5, 0, 255).astype(np.uint8)
out[:, r < R_CORE] = 255

Image.fromarray(out).save(dst)
print(f"wrote {dst}: {nx} x {nz} px, dye fraction {np.mean(out[:, r >= R_CORE] == 0):.3f}")
