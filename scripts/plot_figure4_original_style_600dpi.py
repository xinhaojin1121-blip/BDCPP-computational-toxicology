#!/usr/bin/env python3
"""
1:1 visual match of the author's original Figure 4 layout (Panels A-D full-boxed 0-50 ns time series
+ Panel E 2x5 3D Free Energy Landscape grid with viridis surfaces & top contour projections)
upgraded to all 10 official MSA-backed AlphaFold 3 complexes at 600 DPI.
"""
import os, json
import numpy as np
from scipy import ndimage
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from PIL import Image

BASE = "/Volumes/Lexar/BDCPP/r1_supplemental_analyses/af3_seeded_md"
OUT_DIR = os.path.join(BASE, "figure4_af3_600dpi")
os.makedirs(OUT_DIR, exist_ok=True)

# Exact original order (9 original targets + MIF as 10th, filling 2x5 grid symmetrically!)
# Exact original colors from image4.png!
TARGETS = [
    ("PTGS2_mature",   "PTGS2",  "#E64B35"),
    ("ALOX5",          "ALOX5",  "#4DBBD5"),
    ("CASP9_cat",      "CASP9",  "#00A087"),
    ("NFKBIA_ARD",     "NFKBIA", "#F39B2F"),
    ("ABL1_core",      "ABL1",   "#9A60B4"),
    ("S1PR3_AF3_POPC", "S1PR3",  "#2CBBA8"),
    ("BCL2_dTM",       "BCL2",   "#3C5488"),
    ("SIRT1_cat",      "SIRT1",  "#8C6239"),
    ("ESR1_LBD",       "ESR1",   "#DC498B"),
    ("MIF",            "MIF",    "#6B8E23"),
]

def read_xvg(path, col=1):
    ts, vs = [], []
    with open(path) as f:
        for line in f:
            if not line.strip() or line[0] in "@#":
                continue
            p = line.split()
            ts.append(float(p[0]))
            vs.append(float(p[col]))
    ts, vs = np.array(ts), np.array(vs)
    if ts[-1] > 1000.0:
        ts = ts / 1000.0
    return ts, vs

def smooth(y, w=5):
    if w <= 1 or len(y) < w:
        return y
    if w % 2 == 0:
        w += 1
    k = np.ones(w) / w
    pad = np.pad(y, (w // 2, w // 2), mode="edge")
    return np.convolve(pad, k, mode="valid")[:len(y)]

def free_energy_surface(rmsd, rg, ngrid=55, kt=2.479, vmax=16.0):
    """Smooth thermodynamic 2D KDE Free Energy Landscape: ΔG(x,y) = -kT ln(P/P_max) (0..vmax kJ/mol).
    Global minimum = 0 kJ/mol (deep purple basin); unvisited high-energy plateau capped at vmax (yellow)."""
    n = min(len(rmsd), len(rg))
    x = np.asarray(rmsd[:n], dtype=float)
    y = np.asarray(rg[:n], dtype=float)
    xpad = max((x.max() - x.min()) * 0.22, 0.025)
    ypad = max((y.max() - y.min()) * 0.22, 0.025)
    xg = np.linspace(x.min() - xpad, x.max() + xpad, ngrid)
    yg = np.linspace(y.min() - ypad, y.max() + ypad, ngrid)
    xm, ym = np.meshgrid(xg, yg)
    kde = gaussian_kde(np.vstack([x, y]), bw_method="scott")
    p = kde(np.vstack([xm.ravel(), ym.ravel()])).reshape(xm.shape)
    p_norm = p / np.max(p)
    # Clip tiny density floor so ΔG smoothly plateaus at vmax
    p_floor = np.exp(-vmax / kt)
    g = -kt * np.log(np.maximum(p_norm, p_floor))
    g = np.clip(g, 0.0, vmax)
    return (xm, ym), g

# Load data
ts_data = json.load(open(os.path.join(BASE, "fig4_rmsd_timeseries.json")))
data = {}
for key, label, col in TARGETS:
    d = os.path.join(BASE, f"{key}_af3_md")
    t_ns = np.array(ts_data[key]["t"])
    bb_r = np.array(ts_data[key]["bb_rmsd"])
    lg_r = np.array(ts_data[key]["lig_rmsd"])
    t_rg, rg = read_xvg(os.path.join(d, "gyrate.xvg"), 1)
    t_cm, cm = read_xvg(os.path.join(d, "dist_com_prot_lig.xvg"), 1)
    t_nc, nc = read_xvg(os.path.join(d, "numcont_prot_lig.xvg"), 1)
    data[key] = {
        "label": label, "color": col,
        "t": t_ns, "bb": bb_r, "lig": lg_r,
        "t_rg": t_rg, "rg": rg,
        "t_cm": t_cm, "cm": cm,
        "t_nc": t_nc, "nc": nc,
    }

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.linewidth": 0.95,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "figure.facecolor": "white",
})

# Match original aspect ratio closely (square-ish tall publication plate, 600 DPI!)
fig = plt.figure(figsize=(15.5, 16.0), dpi=600, facecolor="white")

# Top 2x2 time-series (A, B, C, D) + Bottom Panel E (2x5 3D FELs + right colorbar)
outer = gridspec.GridSpec(
    3, 2, figure=fig,
    left=0.055, right=0.975, top=0.968, bottom=0.032,
    height_ratios=[1.0, 1.0, 1.55],
    hspace=0.22, wspace=0.14
)

axA = fig.add_subplot(outer[0, 0])
axB = fig.add_subplot(outer[0, 1])
axC = fig.add_subplot(outer[1, 0])
axD = fig.add_subplot(outer[1, 1])

def style_ts_box(ax, ylabel, letter, leg_loc="upper right"):
    ax.set_xlim(0, 50)
    ax.set_xlabel("Time (ns)", fontsize=11.0, fontweight="bold", color="#111111", labelpad=4)
    ax.set_ylabel(ylabel, fontsize=11.0, fontweight="bold", color="#111111", labelpad=4)
    ax.grid(True, color="#E0E4EA", linewidth=0.65, alpha=0.85, zorder=0)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color("#222222")
        sp.set_linewidth(0.95)
    ax.tick_params(labelsize=9.0, colors="#111111", length=3.5, width=0.9)
    ax.text(-0.088, 1.06, letter, transform=ax.transAxes,
            fontsize=18.0, fontweight="bold", va="top", ha="left", color="#111111")
    leg = ax.legend(loc=leg_loc, ncol=4, frameon=True, facecolor="white",
                    edgecolor="#777777", framealpha=0.94, fontsize=7.6,
                    handlelength=1.45, columnspacing=0.85, handletextpad=0.4, borderpad=0.35)
    leg.get_frame().set_linewidth(0.75)

# Panel A: Backbone RMSD (nm)
for key, label, col in TARGETS:
    d = data[key]
    axA.plot(d["t"], smooth(d["bb"], 5), color=col, lw=1.45, alpha=0.95, label=label, zorder=3)
axA.set_ylim(0, 0.94)
style_ts_box(axA, "RMSD (nm)", "A", leg_loc="upper right")

# Panel B: Radius of gyration (nm)
for key, label, col in TARGETS:
    d = data[key]
    axB.plot(d["t_rg"], smooth(d["rg"], 5), color=col, lw=1.45, alpha=0.95, label=label, zorder=3)
axB.set_ylim(1.32, 3.16)
style_ts_box(axB, "Radius of gyration (nm)", "B", leg_loc="upper right")

# Panel C: Ligand Heavy-Atom RMSD (nm, backbone-aligned, PBC-unwrapped) — replaces non-binding intra-protein H-bonds!
for key, label, col in TARGETS:
    d = data[key]
    axC.plot(d["t"], smooth(d["lig"], 5), color=col, lw=1.45, alpha=0.95, label=label, zorder=3)
axC.set_ylim(0, 1.78)
style_ts_box(axC, "Ligand RMSD (nm)", "C", leg_loc="upper left")

# Panel D: Protein-Ligand COM Distance (nm)
for key, label, col in TARGETS:
    d = data[key]
    axD.plot(d["t_cm"], smooth(d["cm"], 5), color=col, lw=1.45, alpha=0.95, label=label, zorder=3)
axD.set_ylim(0.50, 3.10)
style_ts_box(axD, "Distance (nm)", "D", leg_loc="upper left")

# ==================== PANEL E: 2x5 3D FREE ENERGY LANDSCAPE GRID (EXACT ORIGINAL STYLE) ====================
fig.text(0.015, 0.398, "E", fontsize=18.0, fontweight="bold", va="top", ha="left", color="#111111")

fel_gs = gridspec.GridSpec(
    2, 5, figure=fig,
    left=0.012, right=0.915, top=0.395, bottom=0.025,
    wspace=0.04, hspace=0.14
)

vmax = 16.0
z_top = 19.8
surfaces = []
for key, label, col in TARGETS:
    d = data[key]
    (xm, ym), g = free_energy_surface(d["bb"], d["rg"], ngrid=55, kt=2.479, vmax=vmax)
    surfaces.append((key, label, col, xm, ym, g))

surf_ref = None
for idx, (key, label, col, xm, ym, g) in enumerate(surfaces):
    r, c = idx // 5, idx % 5
    ax = fig.add_subplot(fel_gs[r, c], projection="3d")
    surf_ref = ax.plot_surface(
        xm, ym, g, cmap="viridis", vmin=0.0, vmax=vmax,
        linewidth=0, antialiased=True, shade=True, rstride=1, cstride=1, alpha=0.92
    )
    ax.contour(
        xm, ym, g, zdir="z", offset=19.2,
        levels=np.linspace(0.5, vmax - 1.0, 9), cmap="viridis", vmin=0.0, vmax=vmax, linewidths=0.95
    )
    ax.set_title(label, color=col, fontsize=11.5, fontweight="bold", pad=-1)
    ax.set_xlabel("RMSD (nm)", fontsize=8.0, fontweight="bold", labelpad=-2)
    ax.set_ylabel("Rg (nm)", fontsize=8.0, fontweight="bold", labelpad=-2)
    ax.set_zlabel("ΔG", fontsize=8.0, fontweight="bold", labelpad=-4)
    ax.set_zlim(0, z_top)
    ax.set_zticks([0, 4, 8, 12, 16])
    ax.view_init(elev=25, azim=-55)
    ax.tick_params(axis="x", labelsize=6.5, pad=-2)
    ax.tick_params(axis="y", labelsize=6.5, pad=-2)
    ax.tick_params(axis="z", labelsize=6.5, pad=-2)
    ax.xaxis.set_major_locator(plt.MaxNLocator(4))
    ax.yaxis.set_major_locator(plt.MaxNLocator(4))
    ax.zaxis.set_major_locator(plt.MaxNLocator(5))
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.grid(True, alpha=0.32)

# Clean vertical shared viridis colorbar on the right matching original style
cbar_ax = fig.add_axes([0.928, 0.085, 0.016, 0.255])
cbar = fig.colorbar(surf_ref, cax=cbar_ax)
cbar.set_label("ΔG (kJ/mol)", fontsize=11.0, fontweight="bold", labelpad=8)
cbar.ax.tick_params(labelsize=9.0)
for lab in cbar.ax.get_yticklabels():
    lab.set_fontweight("bold")

out_png  = os.path.join(OUT_DIR, "Figure4_AF3_original_style_600dpi.png")
out_tif  = os.path.join(OUT_DIR, "Figure4_AF3_original_style_600dpi.tiff")
out_pdf  = os.path.join(OUT_DIR, "Figure4_AF3_original_style_600dpi.pdf")
out_prev = os.path.join(OUT_DIR, "Figure4_AF3_original_style_preview.png")

fig.savefig(out_png, dpi=600, facecolor="white")
fig.savefig(out_pdf, dpi=600, facecolor="white")
fig.savefig(out_prev, dpi=160, facecolor="white")
plt.close(fig)

Image.MAX_IMAGE_PIXELS = None
im = Image.open(out_png).convert("RGB")
im.save(out_tif, compression="tiff_lzw", dpi=(600, 600))
print(f"SAVED ORIGINAL-STYLE 600-DPI Figure 4: {im.size[0]}x{im.size[1]} px | PNG={os.path.getsize(out_png)/1e6:.1f} MB | TIFF={os.path.getsize(out_tif)/1e6:.1f} MB | vmax={vmax:.1f} kJ/mol")
