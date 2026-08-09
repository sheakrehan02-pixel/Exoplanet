"""
Bin the folded Pi Mensae light curve and overlay a smoothed transit model.
"""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import lightkurve as lk
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

PERIOD_DAYS = 6.2679
EPOCH_BTJD = 2458325.504 - 2457000.0
N_BINS = 80
SMOOTH_WINDOW = 7  # bins

print("Loading Pi Mensae TESS/SPOC Sector 01...")
search = lk.search_lightcurve("Pi Mensae", mission="TESS", author="SPOC", exptime=120)
lc = search[0].download().remove_nans().remove_outliers().flatten(window_length=401)

folded = lc.fold(period=PERIOD_DAYS, epoch_time=EPOCH_BTJD)
phase = np.asarray(folded.phase.value, dtype=float)
flux = np.asarray(folded.flux.value, dtype=float)

# Sort by phase for smoothing along orbital phase
order = np.argsort(phase)
phase_s = phase[order]
flux_s = flux[order]

# Equal-count bins across full phase, then zoom for plot
edges = np.linspace(-0.5, 0.5, N_BINS + 1)
centers = 0.5 * (edges[:-1] + edges[1:])
binned = np.full(N_BINS, np.nan)
binned_err = np.full(N_BINS, np.nan)
for i in range(N_BINS):
    m = (phase_s >= edges[i]) & (phase_s < edges[i + 1])
    if m.sum() < 3:
        continue
    binned[i] = np.nanmedian(flux_s[m])
    binned_err[i] = 1.253 * np.nanstd(flux_s[m]) / np.sqrt(m.sum())

# Smoothed model: running mean on binned flux (NaN-safe via fill)
finite = np.isfinite(binned)
filled = binned.copy()
filled[~finite] = np.nanmedian(binned[finite])
smooth = uniform_filter1d(filled, size=SMOOTH_WINDOW, mode="nearest")
smooth[~finite] = np.nan

# Depth from binned + smooth near phase 0
oot = np.abs(centers) > 0.05
inn = np.abs(centers) < 0.01
baseline = np.nanmedian(binned[oot])
depth = (baseline - np.nanmin(smooth[inn])) / baseline
print(f"Binned points: {finite.sum()}/{N_BINS}")
print(f"Depth from smoothed model min: {depth * 1e6:.0f} ppm")

fig, ax = plt.subplots(figsize=(9, 4.5))
ax.plot(phase, flux, ".", markersize=1.2, alpha=0.2, color="0.55", label="folded cadences")
ax.errorbar(
    centers,
    binned,
    yerr=binned_err,
    fmt="o",
    ms=4,
    color="C0",
    ecolor="C0",
    elinewidth=0.8,
    capsize=0,
    label=f"binned (n={N_BINS})",
    zorder=3,
)
ax.plot(centers, smooth, "-", color="C3", lw=2, label=f"smoothed model (win={SMOOTH_WINDOW})", zorder=4)
ax.axhline(baseline, color="0.3", lw=0.8, ls="--", alpha=0.7)
ax.set_xlim(-0.12, 0.12)
ax.set_xlabel("Phase (cycles)")
ax.set_ylabel("Normalized flux")
ax.set_title("Pi Mensae c — binned fold + smoothed transit model")
ax.legend(loc="lower right", fontsize=8)
plt.tight_layout()
plt.savefig("pi_mensae_binned_model.png", dpi=150)
print("Saved pi_mensae_binned_model.png")
