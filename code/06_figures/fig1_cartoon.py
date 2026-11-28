import os; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "outputs", "figures"); os.makedirs(OUT, exist_ok=True)
import warnings; warnings.filterwarnings("ignore")
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, Wedge, Ellipse
rng = np.random.default_rng(7)
W = 180/25.4
SAND = "#efdfb4"; ROCK = "#c9c9c9"; ORE = "#c0392b"; BARREN = "#555555"; INK = "#1a1a1a"; BLUE = "#1f4e9c"
VEST = "#f08a24"; SKIN = "#f6d7b8"; HAT = "#f2c200"

def blob(x, y, rx, ry, n=60, wob=0.12, seed=0):
    r = np.random.default_rng(seed); t = np.linspace(0, 2*np.pi, n, endpoint=False)
    k = 1 + wob*(np.sin(2*t + r.uniform(0, 6)) * 0.6 + np.sin(3*t + r.uniform(0, 6)) * 0.5 + np.sin(5*t + r.uniform(0, 6)) * 0.3)
    return np.c_[x + rx*k*np.cos(t), y + ry*k*np.sin(t)]

def surface(xs, seed):
    r = np.random.default_rng(seed)
    return 0.07*np.sin(xs*1.3 + r.uniform(0, 6)) + 0.05*np.sin(xs*2.9 + r.uniform(0, 6))

def ground(ax, cover, seed, labels=False):
    ax.set_xlim(0, 10); ax.set_ylim(-4.3, 6.2); ax.axis("off"); ax.set_aspect("equal", adjustable="datalim")
    xs = np.linspace(0, 10, 80); top = surface(xs, seed); unc = -cover + 0.10*np.sin(xs*0.9 + seed) + 0.05*np.sin(xs*2.3)
    ax.add_patch(Polygon(np.r_[np.c_[xs, top], np.c_[xs[::-1], unc[::-1]]], fc=SAND, ec="none", zorder=1))
    ax.add_patch(Polygon(np.r_[np.c_[xs, unc], [[10, -4.3], [0, -4.3]]], fc=ROCK, ec="none", zorder=1))
    ax.plot(xs, top, color=INK, lw=1.2, zorder=2); ax.plot(xs, unc, color=INK, lw=1.0, zorder=2)
    r = np.random.default_rng(seed)
    for _ in range(int(26*cover) + 6):                      # sand stipple in the cover
        px, py = r.uniform(0.2, 9.8), r.uniform(-cover + 0.18, -0.12); ax.plot([px], [py], ".", color="#9c8440", ms=1.3, zorder=2)
    for _ in range(int(9*(4.3 - cover))):                   # crosses in crystalline basement
        px, py = r.uniform(0.3, 9.7), r.uniform(-4.1, -cover - 0.25); d = 0.09
        ax.plot([px - d, px + d], [py, py], color="#8a8a8a", lw=0.6, zorder=2); ax.plot([px, px], [py - d, py + d], color="#8a8a8a", lw=0.6, zorder=2)
    for gx in r.uniform(0.4, 9.6, 5):                       # spinifex tufts
        g0 = np.interp(gx, xs, top)
        for a in (-0.5, -0.2, 0.1, 0.4): ax.plot([gx, gx + 0.16*np.sin(a)], [g0, g0 + 0.22*np.cos(a)], color="#6f7f3a", lw=0.7, zorder=2)
    if labels:
        ax.text(9.8, -cover/2 - 0.02, "cover", fontsize=5.6, ha="right", va="center", color="#6b5a1e", zorder=6)
        ax.text(9.8, -3.95, "basement", fontsize=5.6, ha="right", va="bottom", color="#333333", zorder=6)
    return lambda x: float(np.interp(x, xs, top))

def geologist(ax, x, y, mood="ok", say=None, flip=1, hammer=True):
    L = dict(color=INK, lw=1.2, solid_capstyle="round", zorder=8)
    ax.plot([x - 0.16, x - 0.22], [y + 0.75, y + 0.06], **L); ax.plot([x + 0.16, x + 0.24], [y + 0.75, y + 0.06], **L)   # legs
    for bx in (x - 0.22, x + 0.24): ax.add_patch(Ellipse((bx + 0.07*flip, y + 0.05), 0.30, 0.13, fc="#5b3a1e", ec=INK, lw=0.8, zorder=9))  # boots
    ax.add_patch(Polygon([[x - 0.27, y + 0.72], [x + 0.27, y + 0.72], [x + 0.21, y + 1.50], [x - 0.21, y + 1.50]], fc=VEST, ec=INK, lw=1.0, zorder=9))  # vest
    ax.plot([x - 0.24, x + 0.24], [y + 1.02, y + 1.02], color="#fff3a0", lw=1.4, zorder=10)                                # reflective band
    sh = y + 1.42
    if mood == "happy":
        ax.plot([x - 0.21, x - 0.50, x - 0.62], [sh, sh + 0.28, sh + 0.66], **L); ax.plot([x + 0.21, x + 0.50, x + 0.62], [sh, sh + 0.28, sh + 0.66], **L)
    elif mood == "shrug":
        ax.plot([x - 0.21, x - 0.46, x - 0.66], [sh, sh - 0.30, sh - 0.05], **L); ax.plot([x + 0.21, x + 0.46, x + 0.66], [sh, sh - 0.30, sh - 0.05], **L)
    elif mood == "think":
        ax.plot([x - 0.21, x - 0.40, x - 0.34], [sh, sh - 0.42, sh - 0.72], **L); ax.plot([x + 0.21, x + 0.42, x + 0.16], [sh, sh - 0.25, sh + 0.33], **L)
    else:
        ax.plot([x - 0.21, x - 0.40, x - 0.36], [sh, sh - 0.40, sh - 0.74], **L); ax.plot([x + 0.21, x + 0.42, x + 0.50], [sh, sh - 0.40, sh - 0.70], **L)
        if hammer:
            hx, hy = x + 0.50, sh - 0.70
            ax.plot([hx, hx + 0.10], [hy + 0.10, hy - 0.42], color="#7a4a1c", lw=1.3, zorder=8); ax.plot([hx - 0.02, hx + 0.26], [hy - 0.40, hy - 0.44], color="#444444", lw=2.0, zorder=8)
    hy = y + 1.86
    ax.add_patch(Circle((x, hy), 0.30, fc=SKIN, ec=INK, lw=1.0, zorder=11))
    ax.add_patch(Wedge((x, hy + 0.10), 0.34, 0, 180, fc=HAT, ec=INK, lw=0.9, zorder=12)); ax.plot([x - 0.44, x + 0.44], [hy + 0.10, hy + 0.10], color=INK, lw=1.1, zorder=12)
    for ex in (-0.11, 0.11): ax.plot([x + ex + 0.03*flip], [hy - 0.02], ".", color=INK, ms=2.2, zorder=13)
    tt = np.linspace(-1, 1, 12); m = {"happy": -0.08*(1 - tt**2), "ok": 0*tt, "think": 0.02*tt, "shrug": 0.06*(1 - tt**2)}[mood]
    ax.plot(x + 0.13*tt, hy - 0.15 + m + (0.03 if mood == "shrug" else 0), color=INK, lw=0.9, zorder=13)
    if mood == "shrug":
        for ex in (-0.11, 0.11): ax.plot([x + ex - 0.06, x + ex + 0.06], [hy + 0.07 + 0.02*np.sign(ex), hy + 0.07 - 0.02*np.sign(ex)], color=INK, lw=0.7, zorder=13)
    if say:
        ax.annotate(say, xy=(x + 0.25*flip, hy + 0.42), xytext=(x + 0.55*flip, hy + 1.0), fontsize=6.4, ha="left" if flip > 0 else "right", va="bottom", zorder=14,
                    linespacing=1.1, bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.6", fc="white", ec=INK, lw=0.9), arrowprops=dict(arrowstyle="-", lw=0.9, color=INK))

def rig(ax, x, y, depth):
    L = dict(color=INK, lw=1.1, zorder=7)
    ax.plot([x - 0.38, x - 0.08, x + 0.08, x + 0.38], [y, y + 1.55, y + 1.55, y], **L)                 # derrick
    for a, b in ((0.25, 0.55), (0.55, 0.9), (0.9, 1.25)):
        w0, w1 = 0.38 - 0.19*a, 0.38 - 0.19*b; ax.plot([x - w0, x + w1], [y + a, y + b], color=INK, lw=0.6, zorder=7); ax.plot([x + w0, x - w1], [y + a, y + b], color=INK, lw=0.6, zorder=7)
    ax.add_patch(Polygon([[x + 0.45, y + 0.12], [x + 1.25, y + 0.12], [x + 1.25, y + 0.48], [x + 1.0, y + 0.48], [x + 0.9, y + 0.70], [x + 0.45, y + 0.70]], fc="#dfe7ee", ec=INK, lw=0.9, zorder=7))  # truck
    for wx in (x + 0.63, x + 1.07): ax.add_patch(Circle((wx, y + 0.11), 0.12, fc="#333333", ec=INK, lw=0.6, zorder=8))
    ax.plot([x, x], [y + 1.5, -depth], color=BLUE, lw=1.5, zorder=4)
    ax.add_patch(Polygon([[x - 0.11, -depth], [x + 0.11, -depth], [x, -depth - 0.24]], fc=BLUE, ec=INK, lw=0.5, zorder=5))

def plane(ax, bump, x0, label=False):
    xs = np.linspace(0.5, 8.15, 200); ys = 4.55 + bump*np.exp(-((xs - x0)/0.95)**2)
    ax.plot(xs, ys, color=BLUE, lw=1.4, zorder=6)
    px, py = 8.85, 4.62
    ax.add_patch(Polygon([[px - 0.62, py + 0.02], [px - 0.40, py + 0.04], [px - 0.52, py + 0.36], [px - 0.66, py + 0.36]], fc="white", ec=INK, lw=0.8, zorder=7))   # tail fin
    ax.add_patch(Ellipse((px, py), 1.25, 0.30, fc="white", ec=INK, lw=0.9, zorder=8))                                                             # fuselage
    ax.add_patch(Polygon([[px - 0.22, py - 0.03], [px + 0.20, py - 0.03], [px + 0.02, py - 0.30], [px - 0.26, py - 0.30]], fc="#dfe7ee", ec=INK, lw=0.8, zorder=9))  # near wing
    ax.add_patch(Polygon([[px + 0.28, py + 0.02], [px + 0.46, py + 0.02], [px + 0.40, py + 0.11], [px + 0.30, py + 0.11]], fc="#9fc3e6", ec=INK, lw=0.5, zorder=9))  # cockpit
    ax.plot([px + 0.66, px + 0.66], [py - 0.20, py + 0.20], color=INK, lw=1.0, zorder=9)                                                          # propeller
    if label: ax.text(0.5, 5.05, "survey response", fontsize=5.6, color=BLUE, ha="left")

def orebody(ax, x, y, rx, ry, c, seed, lab=None):
    ax.add_patch(Polygon(blob(x, y, rx, ry, seed=seed), fc=c, ec=INK, lw=1.1, zorder=3))
    if lab: ax.text(x, y, lab, fontsize=5.8, color="white", ha="center", va="center", zorder=5, fontweight="bold", linespacing=1.0)

def tag(ax, letter, verdict, col):
    ax.text(0.01, 0.985, letter.lower(), transform=ax.transAxes, fontsize=11, fontweight="bold", va="top")
    if verdict: ax.text(0.5, -0.02, verdict, transform=ax.transAxes, fontsize=7.4, ha="center", va="top", color=col, fontweight="bold")

with plt.xkcd(scale=0.7, length=110, randomness=2.5):
    plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "font.family": ["Comic Relief", "DejaVu Sans"], "path.effects": []})
    fig, axs = plt.subplots(2, 3, figsize=(W, W*0.74)); axs = axs.ravel()
    ax = axs[0]; g = ground(ax, 0.85, 1, labels=True); orebody(ax, 5.2, -2.0, 1.55, 0.72, ORE, 3, "ore"); plane(ax, 0.8, 5.2, label=True); rig(ax, 5.2, g(5.2), 1.25)
    geologist(ax, 2.2, g(2.2), "happy", "Found it!"); tag(ax, "A", "Discovery", "#1b7837")
    ax = axs[1]; g = ground(ax, 2.4, 2); orebody(ax, 5.9, -3.35, 0.75, 0.38, ORE, 5, "ore"); plane(ax, 0.0, 5); rig(ax, 5.9, g(5.9), 1.6)
    geologist(ax, 2.2, g(2.2), "ok", "Nothing here."); tag(ax, "B", "Missed", "#b2182b")
    ax = axs[2]; g = ground(ax, 0.85, 3); orebody(ax, 5.2, -2.0, 1.55, 0.72, BARREN, 8, "barren\niron oxide"); plane(ax, 0.8, 5.2); rig(ax, 5.2, g(5.2), 1.25)
    geologist(ax, 2.0, g(2.0), "shrug", "It looked\nlike ore..."); tag(ax, "C", "False alarm", "#b35806")
    ax = axs[3]; g = ground(ax, 0.85, 4); plane(ax, 0.0, 5); rig(ax, 5.2, g(5.2), 2.6)
    geologist(ax, 2.2, g(2.2), "ok", "Nothing here,\nfor certain."); tag(ax, "D", "Truly empty", "#1b7837")
    ax = axs[4]; g = ground(ax, 2.4, 5)
    for xx, yy, s in ((2.6, -3.3, 15), (5.0, -3.1, 19), (7.5, -3.4, 15)): ax.text(xx, yy, "?", fontsize=s, ha="center", va="center", color="#333333", zorder=6)
    ax.add_patch(Polygon(blob(6.9, g(6.9) + 0.33, 0.36, 0.33, wob=0.25, seed=11), fc="none", ec="#8a7a4a", lw=0.8, zorder=7))                   # tumbleweed
    ax.add_patch(Polygon(blob(6.9, g(6.9) + 0.33, 0.22, 0.20, wob=0.35, seed=12), fc="none", ec="#8a7a4a", lw=0.6, zorder=7))
    for k in range(3): ax.plot([7.5 + 0.35*k, 7.75 + 0.35*k], [g(7.5) + 0.25 + 0.05*k]*2, color="#8a7a4a", lw=0.6)
    tag(ax, "E", "Never tested", "#444444")
    # F: the map the explorer is left with
    ax = axs[5]; ax.set_xlim(0, 10); ax.set_ylim(-4.3, 6.2); ax.axis("off"); ax.set_aspect("equal", adjustable="datalim")
    sheet = np.array([[4.3, -3.2], [9.7, -3.5], [9.9, 4.2], [4.5, 4.5]])
    ax.add_patch(Polygon(sheet + [0.12, -0.12], fc="#bbbbbb", ec="none", zorder=1)); ax.add_patch(Polygon(sheet, fc="#fffdf3", ec=INK, lw=1.2, zorder=2))
    cells = {"A": (5.75, 2.9), "B": (8.45, 2.7), "C": (7.1, 0.5), "D": (5.75, -1.9), "E": (8.45, -2.1)}
    for k, (cx, cy) in cells.items():
        ax.add_patch(Polygon(blob(cx, cy, 1.0, 0.9, wob=0.07, seed=ord(k)), fc="none", ec="#999999", lw=0.8, ls=(0, (3, 2)), zorder=3))
        ax.text(cx - 0.9, cy + 0.85, k.lower(), fontsize=7, fontweight="bold", color="#555555", zorder=4)
    ax.add_patch(Circle(cells["A"], 0.30, fc=ORE, ec=INK, lw=1.0, zorder=4))
    cx, cy = cells["C"]; ax.add_patch(Circle((cx, cy), 0.30, fc="white", ec=INK, lw=1.0, zorder=4)); ax.plot([cx - 0.36, cx + 0.36], [cy - 0.36, cy + 0.36], color=INK, lw=1.1, zorder=5); ax.plot([cx - 0.36, cx + 0.36], [cy + 0.36, cy - 0.36], color=INK, lw=1.1, zorder=5)
    for k in "BDE": ax.text(cells[k][0], cells[k][1] - 0.05, "blank", fontsize=6.2, ha="center", va="center", color="#888888", style="italic", zorder=4)
    ax.plot([0.2, 3.4], [-3.6, -3.6], color=INK, lw=1.2)
    geologist(ax, 1.0, -3.6, "think", "Which blank\nis which?", hammer=False); tag(ax, "F", "The map of discoveries", INK)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.985, bottom=0.05, wspace=0.04, hspace=0.14)
    fig.savefig(OUT + "/fig1_cartoon.png", dpi=400, facecolor="white"); fig.savefig(OUT + "/fig1_cartoon.pdf", facecolor="white")
