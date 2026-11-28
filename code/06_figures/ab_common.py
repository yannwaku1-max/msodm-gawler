"""Helpers for the revision-3 three-panel maps (fig4_architecture_ab.py, fig5_observation_ab.py).
Layout in millimetres, explanation strips drawn as plain boxed swatches / line samples. geomap.py is not edited."""
import os, numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import geomap as gm, mapstyle as ms, fig236_common as cm

F = gm.FRAME
PW = 54.5; PH = PW*(F[3]-F[2])/(F[1]-F[0]); GAP = 3.0; L = 9.0; R = 1.5; T = 1.5; TICK = 5.5

def three_panels(strip_mm):
    """Figure 180 mm wide with three whole-craton panels and an explanation strip (mm coordinates) below."""
    FW = L+3*PW+2*GAP+R; FH = T+PH+TICK+strip_mm+1.0
    fig = plt.figure(figsize=(FW*gm.MM, FH*gm.MM))
    axs = [fig.add_axes([(L+i*(PW+GAP))/FW, (FH-T-PH)/FH, PW/FW, PH/FH]) for i in range(3)]
    sx = fig.add_axes([L/FW, 1.0/FH, (3*PW+2*GAP)/FW, strip_mm/FH]); sx.set_xlim(0, 3*PW+2*GAP); sx.set_ylim(0, strip_mm); sx.axis("off")
    return fig, axs, sx, FW, FH

def panel_frame(ax, i, letter):
    gm.frame(ax, step=2, labels=("bottom", "left") if i == 0 else ("bottom",), fs=5.5)
    gm.panel_letter(ax, letter, loc=(0.04, 0.955))

def furniture(ax):
    gm.scale_bar(ax, 200, loc=(0.06, 0.04), fs=5.5); gm.north_arrow(ax, loc=(0.92, 0.865), size=0.07, fs=6.5)

def overlays(ax, faults=True, fault_color="#555555"):
    if faults: ms.first_order_faults().plot(ax=ax, color=fault_color, linewidth=0.35, zorder=22)
    gm.craton_outline(ax, lw=1.0, linestyle=(0, (6, 2)))
    io = cm.iocg9(); od = io.name.eq("OLYMPIC DAM")
    gm.deposits(ax, io.x[~od], io.y[~od], size=9); gm.deposits(ax, io.x[od], io.y[od], size=18, zorder=41)
    return io

# ---- explanation strip primitives (strip axes in mm; y measured from the top of the strip)
BW, BH = 5.0, 2.6
def _y(sx, y): return sx.get_ylim()[1]-y
def head(sx, x, y, s, fs=gm.FS):
    sx.text(x, _y(sx, y), s, fontsize=fs, fontweight="bold", ha="left", va="center")
def swatch(sx, x, y, color, s, fs=gm.FS):
    sx.add_patch(Rectangle((x, _y(sx, y)-BH/2), BW, BH, fc=color, ec=gm.INK, lw=0.5))
    sx.text(x+BW+1.3, _y(sx, y), s, fontsize=fs, ha="left", va="center")
def lsample(sx, x, y, s, fs=gm.FS, **k):
    sx.plot([x, x+BW], [_y(sx, y)]*2, **k); sx.text(x+BW+1.3, _y(sx, y), s, fontsize=fs, ha="left", va="center")
def dsample(sx, x, y, s, fs=gm.FS, size=9, fc=gm.DEP_FC, ec=gm.INK, lw=0.5):
    sx.scatter([x+BW/2], [_y(sx, y)], s=size, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=5)
    sx.text(x+BW+1.3, _y(sx, y), s, fontsize=fs, ha="left", va="center")
def note(sx, x, y, s, fs=gm.FS, **k):
    sx.text(x, _y(sx, y), s, fontsize=fs, ha="left", va="center", **k)

def craton_mask(shape, ext):
    """Cells of a north-up grid (extent xmin, xmax, ymin, ymax) whose centre lies inside the Gawler Craton outline."""
    from rasterio.features import rasterize
    from rasterio.transform import from_bounds
    ny, nx = shape
    return rasterize([(g, 1) for g in ms.craton().geometry], out_shape=shape, transform=from_bounds(ext[0], ext[2], ext[1], ext[3], nx, ny),
                     fill=0, dtype="uint8").astype(bool)
