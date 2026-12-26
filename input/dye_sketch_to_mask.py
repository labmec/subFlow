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

The dye region is not traced pixel by pixel, because the blur of the dashed line
and stray marks of the drawing would give jagged edges. It is rebuilt from:
  - a horizontal cut at the bottom (median edge position); at the top the dye is
    extended to the lid, z = 0.8 m (the sketch leaves a gap of about 7 mm there)
  - on each side, a smoothed outer radius as a function of the height
This assumes that at every height the dye extends from the core to one outer radius.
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
SMOOTH_ROWS = 3.0  # std. dev. of the profile smoothing (sketch rows)
EDGE_ROWS = 6      # rows next to the top/bottom edge whose outer radius is extrapolated
FIT_ROWS = 12      # rows used for that extrapolation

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

# top and bottom edges of the drawn dye: median over the columns of the first and last dye pixel
# (pixel centres have integer coordinates, so the pixel edges are at +-0.5).
# The bottom is measured in the columns that contain dye in the lowest part only.
rows = np.arange(dye.shape[0])
first = np.array([np.flatnonzero(c)[0] for c in dye.T if c.any()])
last = np.array([np.flatnonzero(c)[-1] for c in dye.T if c.any()])
y_top = np.median(first) - 0.5
y_bot = np.median(last[last > last.max() - 15]) + 0.5


def outer_profile(sign):
    """Rows between y_top and y_bot and smoothed distance axis -> outer dye edge."""
    ys = rows[(rows > y_top) & (rows < y_bot)]
    dist = sign * (np.arange(dye.shape[1]) - X_AXIS)
    ext = np.array([dist[dye[y] & (dist > 0)].max() + 0.5 for y in ys])
    # the corners are rounded or have spikes: extrapolate the profile linearly there
    n, m = EDGE_ROWS, EDGE_ROWS + FIT_ROWS
    ext[:n] = np.polyval(np.polyfit(ys[n:m], ext[n:m], 1), ys[:n])
    ext[-n:] = np.polyval(np.polyfit(ys[-m:-n], ext[-m:-n], 1), ys[-n:])
    ext = ndimage.median_filter(ext, size=5, mode="nearest")
    return ys, ndimage.gaussian_filter1d(ext, SMOOTH_ROWS, mode="nearest")


nx, nz = int(round(2 * R_OUT / RES)), int(round(HEIGHT / RES))
x = -R_OUT + (np.arange(nx) + 0.5) * RES          # signed radius
z = HEIGHT - (np.arange(nz) + 0.5) * RES
r = np.abs(x)

# radial map: r in [R_CORE, R_OUT] -> |dx| in [HW_PX, edge distance], per side
edge = np.where(x < 0, X_AXIS - X_LEFT, X_RIGHT - X_AXIS)
dx = HW_PX + (r - R_CORE) / (R_OUT - R_CORE) * (edge - HW_PX)
py = Y_TOP + (HEIGHT - z) / HEIGHT * (Y_BOT - Y_TOP)

ext = np.where(x[None, :] < 0,
               np.interp(py, *outer_profile(-1))[:, None],
               np.interp(py, *outer_profile(+1))[:, None])
inside = py <= y_bot  # no upper limit: above y_top the outer radius is held constant up to the lid
out = np.where(inside[:, None] & (dx[None, :] <= ext), 0, 255).astype(np.uint8)
out[:, r < R_CORE] = 255

Image.fromarray(out).save(dst)
print(f"wrote {dst}: {nx} x {nz} px, dye fraction {np.mean(out[:, r >= R_CORE] == 0):.3f}")
