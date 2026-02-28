#!/usr/bin/env python3
"""Plot xsec sweep results from CSV."""

import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import interp1d

csv_path = sys.argv[1] if len(sys.argv) > 1 else "results.csv"
df = pd.read_csv(csv_path)

# Derived columns
df["strip_width_mm"] = df["strip_width"] * 1e3
df["substrate_thickness_mm"] = df["substrate_thickness"] * 1e3
df["freq_GHz"] = df["frequency"] / 1e9

# Combined substrate variant label: "ro5880 (0.503mm)" or just "0.503mm" if one material
materials = df["substrate_material"].unique()
if len(materials) == 1:
    df["substrate"] = df["substrate_thickness_mm"].map(lambda t: f"{t:.3g}mm")
else:
    df["substrate"] = (
        df["substrate_material"] + " (" +
        df["substrate_thickness_mm"].map(lambda t: f"{t:.3g}mm") + ")"
    )

# Z0, eps_eff, L, C are frequency-independent — pick one freq for those plots
f0 = df["frequency"].min()
dc = df[df["frequency"] == f0]

# Pick a representative substrate variant for single-variant plots
substrate_variants = dc.sort_values(["substrate_material", "substrate_thickness"])[
    "substrate"
].unique()
sub_mid = substrate_variants[len(substrate_variants) // 2]

fig, axes = plt.subplots(2, 3, figsize=(16, 9))

# ── Z0 vs strip width with 50Ω target ──
ax = axes[0, 0]
target_z0 = 50.0
for variant, g in dc.groupby("substrate"):
    g = g.sort_values("strip_width_mm")
    ax.plot(g["strip_width_mm"], g["Z0"], label=variant)
    # Find 50Ω crossing
    w = g["strip_width_mm"].values
    z = g["Z0"].values
    if z.min() < target_z0 < z.max():
        f_inv = interp1d(z, w)
        w50 = float(f_inv(target_z0))
        ax.plot(w50, target_z0, "o", color="k", ms=5, zorder=5)
        ax.annotate(
            f"{w50:.2f}mm",
            (w50, target_z0),
            textcoords="offset points",
            xytext=(5, 5),
            fontsize=7,
        )
ax.axhline(target_z0, color="k", ls="--", lw=0.8, alpha=0.5, label="50 \u03a9")
ax.set_xlabel("Strip width (mm)")
ax.set_ylabel("Z\u2080 (\u03a9)")
ax.set_title("Characteristic impedance")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# ── eps_eff vs strip width ──
ax = axes[0, 1]
for variant, g in dc.groupby("substrate"):
    g = g.sort_values("strip_width_mm")
    ax.plot(g["strip_width_mm"], g["eps_eff"], label=variant)
ax.set_xlabel("Strip width (mm)")
ax.set_ylabel("\u03b5\u1d49\u1da0\u1da0")
ax.set_title("Effective permittivity")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# ── L and C vs strip width ──
ax = axes[0, 2]
ax2 = ax.twinx()
colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
for i, (variant, g) in enumerate(dc.groupby("substrate")):
    g = g.sort_values("strip_width_mm")
    c = colors[i % len(colors)]
    ax.plot(g["strip_width_mm"], g["L"] * 1e6, color=c, ls="-",
            label=f"L ({variant})")
    ax2.plot(g["strip_width_mm"], g["C"] * 1e12, color=c, ls="--",
             label=f"C ({variant})")
ax.set_xlabel("Strip width (mm)")
ax.set_ylabel("L (\u03bcH/m)")
ax2.set_ylabel("C (pF/m)")
ax.set_title("Inductance (solid) & Capacitance (dashed)")
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1 + lines2, labels1 + labels2, fontsize=6, loc="center right")
ax.grid(True, alpha=0.3)

# ── Alpha vs strip width at selected frequencies ──
ax = axes[1, 0]
sub_t = df[df["substrate"] == sub_mid]
freqs = sorted(sub_t["frequency"].unique())
freq_indices = np.linspace(0, len(freqs) - 1, min(5, len(freqs)), dtype=int)
for fi in freq_indices:
    freq = freqs[fi]
    g = sub_t[sub_t["frequency"] == freq].sort_values("strip_width_mm")
    ax.plot(g["strip_width_mm"], g["alpha_dB_m"], label=f"{freq/1e9:.1f} GHz")
    # Mark the minimum-loss width
    imin = g["alpha_dB_m"].idxmin()
    ax.plot(g.loc[imin, "strip_width_mm"], g.loc[imin, "alpha_dB_m"],
            "v", color="k", ms=4, zorder=5)
ax.set_xlabel("Strip width (mm)")
ax.set_ylabel("Attenuation (dB/m)")
ax.set_title(f"Loss vs width ({sub_mid})")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# ── Attenuation heatmap: strip_width × frequency ──
ax = axes[1, 1]
piv = sub_t.pivot_table(values="alpha_dB_m", index="strip_width_mm",
                        columns="freq_GHz", aggfunc="mean")
W, F = np.meshgrid(piv.columns.values, piv.index.values)
im = ax.pcolormesh(W, F, piv.values, shading="auto", cmap="magma_r")
cb = fig.colorbar(im, ax=ax)
cb.set_label("dB/m")
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("Strip width (mm)")
ax.set_title(f"Attenuation ({sub_mid})")

# ── R vs frequency ──
ax = axes[1, 2]
widths = sorted(sub_t["strip_width"].unique())
w_indices = np.linspace(0, len(widths) - 1, min(6, len(widths)), dtype=int)
for wi in w_indices:
    w = widths[wi]
    g = sub_t[sub_t["strip_width"] == w].sort_values("freq_GHz")
    ax.plot(g["freq_GHz"], g["R"], label=f"w={w*1e3:.1f}mm")
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("R (\u03a9/m)")
ax.set_title(f"Series resistance ({sub_mid})")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

fig.suptitle("xsec sweep results", fontsize=14, fontweight="bold")
fig.tight_layout()
plt.savefig("results.png", dpi=150)
print(f"Saved results.png")
plt.show()
