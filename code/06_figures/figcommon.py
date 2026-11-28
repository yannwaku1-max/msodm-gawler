"""Helpers shared by fig4/fig5/fig7 (does not modify mapstyle.py)."""
import os, numpy as np, pandas as pd, matplotlib.pyplot as plt
import mapstyle as ms
S2 = ms.S2
V2 = os.path.join(S2, "24_PROXY_INTEGRATION_AND_INFLUENCE_v2")
V3 = os.path.join(S2, "24_PROXY_INTEGRATION_AND_INFLUENCE_v3")
LABELS = os.path.join(S2, "21_ML_OCCURRENCE_MODELLING_v2", "09_ML_AUDIT", "REPRODUCIBILITY_PACKAGE", "LABEL_AND_FOLD_TABLE.csv")
STACK = os.path.join(S2, "21_ML_OCCURRENCE_MODELLING_v1", "20_PREDICTORS", "predictor_stack_craton_5km.parquet")
MM = ms.MM
FRAME_W_KM = (ms.FRAME[1]-ms.FRAME[0])/1000.0
ASPECT = (ms.FRAME[3]-ms.FRAME[2])/(ms.FRAME[1]-ms.FRAME[0])

def sites():
    return pd.read_csv(LABELS)[["site_name", "easting_EPSG9473", "northing_EPSG9473", "cluster_id"]]

STAR_FC = "#f2c200"; STAR_LABEL = "IOCG deposit used to fit the occurrence model (n = 9)"
def stars(ax, s=None, size=30, fc=STAR_FC):
    s = sites() if s is None else s
    return ax.scatter(s.easting_EPSG9473, s.northing_EPSG9473, marker="*", s=size, facecolor=fc,
                      edgecolor="black", linewidth=0.4, zorder=40)
def star_handle(ms_=6.5):
    from matplotlib.lines import Line2D
    return Line2D([], [], marker="*", ls="", mfc=STAR_FC, mec="black", mew=0.4, ms=ms_, label=STAR_LABEL)

class MMFig:
    """Figure laid out in millimetres from the top-left corner."""
    def __init__(self, w_mm, h_mm):
        self.w, self.h = w_mm, h_mm
        self.fig = plt.figure(figsize=(w_mm*MM, h_mm*MM))
    def ax(self, left, top, width, height, **kw):
        return self.fig.add_axes([left/self.w, 1-(top+height)/self.h, width/self.w, height/self.h], **kw)
    def text(self, x, top, s, **kw):
        return self.fig.text(x/self.w, 1-top/self.h, s, **kw)

def scale_denominator(panel_w_mm):
    return FRAME_W_KM*1e6/panel_w_mm

def clean(ax):
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(length=2, width=0.5)

def scale_bar(ax, length_km=200, loc=(0.05, 0.035), frame=ms.FRAME):
    """Scale bar for narrow (about 52 mm) panels: end labels only, so they cannot collide."""
    from matplotlib.patches import Rectangle
    w = frame[1]-frame[0]; h = frame[3]-frame[2]
    x0 = frame[0]+loc[0]*w; y0 = frame[2]+loc[1]*h; L = length_km*1000; t = 0.008*h
    ax.add_patch(Rectangle((x0, y0), L/2, t, fc="k", ec="k", lw=0.4, zorder=50))
    ax.add_patch(Rectangle((x0+L/2, y0), L/2, t, fc="w", ec="k", lw=0.4, zorder=50))
    ax.text(x0, y0+t*1.6, "0", ha="center", va="bottom", fontsize=5.5, zorder=50)
    ax.text(x0+L, y0+t*1.6, f"{length_km} km", ha="center", va="bottom", fontsize=5.5, zorder=50)

def sig2(val):
    """Two significant figures, plain notation down to 1e-3, else m.me-x."""
    if val >= 0.1: return f"{val:.2f}"
    if val >= 0.01: return f"{val:.3f}"
    if val >= 0.001: return f"{val:.4f}"
    return f"{val:.1e}".replace("e-0", "e-")
