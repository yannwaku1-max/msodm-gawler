"""Helpers for the drafted-style figures fig5_detection / fig6_occurrence / fig7_support (revision 3).
Uses geomap.py unmodified; everything here is layout only (no data values)."""
import os, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import geomap as gm, figcommon as fc
INK = gm.INK; FS = gm.FS; SMALL = 5.5
DASH = (0, (6, 2))
MMFig = fc.MMFig

def map_axes(F, left, top, w, labels):
    ax = F.ax(left, top, w, w*fc.ASPECT); gm.frame(ax, labels=labels); return ax

def finish_map(ax, letter, sites, sb_loc=(0.05, 0.05), sb_km=200, halo=True):
    gm.craton_outline(ax, lw=1.0, linestyle=DASH)
    if halo: ax.scatter(sites.easting_EPSG9473, sites.northing_EPSG9473, s=17, facecolor="white", edgecolor="none", zorder=39)
    gm.deposits(ax, sites.easting_EPSG9473, sites.northing_EPSG9473, size=8)
    gm.scale_bar(ax, sb_km, loc=sb_loc, fs=SMALL); gm.north_arrow(ax, loc=(0.925, 0.845), size=0.065, fs=6.5)
    gm.panel_letter(ax, letter)
    ax.set_xlim(gm.FRAME[0], gm.FRAME[1]); ax.set_ylim(gm.FRAME[2], gm.FRAME[3])

def chart(ax):
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_linewidth(0.7); ax.spines[sp].set_color(INK)
    ax.tick_params(length=2.5, width=0.6, labelsize=6, color=INK)

def chart_letter(ax, s, dx_mm=-9.0, w_mm=None):
    s = s.lower()
    """Plain capital panel letter above the top-left corner of a chart."""
    fig = ax.figure; bb = ax.get_position(); W = fig.get_figwidth()*25.4
    fig.text(bb.x0+dx_mm/W, bb.y1, s, fontsize=10, fontweight="bold", ha="left", va="bottom")

class Strip:
    """Explanation strip drawn in millimetres (origin top-left): small boxed swatches, line samples and dots with plain labels."""
    def __init__(self, F, left, top, width, height):
        self.ax = F.ax(left, top, width, height); self.ax.set_xlim(0, width); self.ax.set_ylim(height, 0); self.ax.axis("off")
        self.fig = F.fig; self.W = F.w; self.bw, self.bh = 4.2, 2.5
    def _wmm(self, t):
        self.fig.canvas.draw(); bb = t.get_window_extent(self.fig.canvas.get_renderer())
        return bb.width/self.fig.dpi*25.4
    def text(self, x, y, s, bold=False, fs=None, **k):
        t = self.ax.text(x, y, s, fontsize=fs or FS, fontweight="bold" if bold else "normal", ha="left", va="center", color=INK, **k)
        return x+self._wmm(t)
    def box(self, x, y, color, label, hatch=None):
        self.ax.add_patch(Rectangle((x, y-self.bh/2), self.bw, self.bh, fc=color, ec=INK, lw=0.5, hatch=hatch))
        return self.text(x+self.bw+1.2, y, label)
    def line(self, x, y, label, lw=0.8, ls="-", color=INK, length=7.0):
        self.ax.plot([x, x+length], [y, y], color=color, lw=lw, ls=ls, solid_capstyle="butt", dash_capstyle="butt")
        return self.text(x+length+1.2, y, label)
    def dot(self, x, y, label, fc=gm.DEP_FC, ms_=3.6, **k):
        self.ax.plot([x+self.bw/2], [y], marker="o", ls="", mfc=fc, mec=INK, mew=0.5, ms=ms_, **k)
        return self.text(x+self.bw+1.2, y, label)
    def boxes(self, x, y, items, gap=3.2):
        for c, lab in items: x = self.box(x, y, c, lab)+gap
        return x
