"""
Full transit pipeline on a new target: download → flatten → BLS period →
fold → depth/size → binned + smoothed model.
"""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import lightkurve as lk
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

TARGET = "WASP-18"
R_SUN_TO_REARTH = 109.2
N_BINS = 80
SMOOTH_WINDOW = 5

print(f"=== Pipeline: {TARGET} ===")
print("Searching MAST for TESS/SPOC...")
search = lk.search_lightcurve(TARGET, mission="TESS", author="SPOC", exptime=120)
print(search)
lc = search[0].download().remove_nans().remove_outliers().flatten(window_length=401)
print(f"Using {search[0].mission}: {len(lc)} cadences")

# Stellar radius from lightkurve metadata if present (TIC catalog)
meta = lc.meta
rstar = meta.get("RADIUS") or meta.get("STELLAR_RADIUS")
print(f"Catalog R_star: {rstar} R_sun" if rstar else "No R_star in metadata — reporting R_p/R_star only")

print("\nRunning BLS periodogram (0.5–10 d)...")
bls = lc.to_periodogram(method="bls", minimum_period=0.5, maximum_period=10, frequency_factor=5)
period = bls.period_at_max_power
t0 = bls.transit_time_at_max_power
print(f"BLS peak: P = {period:.5f}, t0 = {t0}")

folded = lc.fold(period=period, epoch_time=t0)
phase = np.asarray(folded.phase.value, dtype=float)
flux = np.asarray(folded.flux.value, dtype=float)

oot = np.abs(phase) > 0.05
# Adaptive in-transit window from BLS duration if available
duration = getattr(bls, "duration_at_max_power", None)
if duration is not None:
    half_width = 0.5 * (duration.to(period.unit) / period).value  # in cycles
    half_width = float(np.clip(half_width * 0.6, 0.005, 0.04))
else:
    half_width = 0.01
inn = np.abs(phase) < half_width

baseline = np.nanmedian(flux[oot])
in_transit = np.nanmedian(flux[inn])
depth = (baseline - in_transit) / baseline
depth_ppm = depth * 1e6
rp_rs = np.sqrt(max(depth, 0.0))

print("\n--- Size from depth ---")
print(f"In-transit window: |phase| < {half_width:.4f}  ({inn.sum()} points)")
print(f"Depth: {depth_ppm:.0f} ppm ({depth * 100:.3f}%)")
print(f"R_p / R_star = √depth = {rp_rs:.4f} ({rp_rs * 100:.2f}% of star)")
if rstar and depth > 0:
    rp_re = rp_rs * float(rstar) * R_SUN_TO_REARTH
    print(f"R_p ≈ {rp_re:.2f} R_earth  (R_star={float(rstar):.2f} R_sun)")

# Bin + smooth
order = np.argsort(phase)
phase_s, flux_s = phase[order], flux[order]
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

finite = np.isfinite(binned)
filled = binned.copy()
filled[~finite] = np.nanmedian(binned[finite])
smooth = uniform_filter1d(filled, size=SMOOTH_WINDOW, mode="nearest")
smooth[~finite] = np.nan

# Periodogram figure
fig1, ax1 = plt.subplots(figsize=(9, 3.5))
bls.plot(ax=ax1, view="period")
ax1.axvline(period.value, color="C3", ls="--", lw=1, label=f"P={period.value:.4f} d")
ax1.legend(loc="upper right", fontsize=8)
ax1.set_title(f"{TARGET} — BLS periodogram")
plt.tight_layout()
plt.savefig("wasp18_bls.png", dpi=150)

# Folded + binned + model
fig2, ax2 = plt.subplots(figsize=(9, 4.5))
ax2.plot(phase, flux, ".", ms=1.2, alpha=0.2, color="0.55", label="folded cadences")
ax2.errorbar(
    centers, binned, yerr=binned_err, fmt="o", ms=4, color="C0",
    ecolor="C0", elinewidth=0.8, capsize=0, label=f"binned (n={N_BINS})", zorder=3,
)
ax2.plot(centers, smooth, "-", color="C3", lw=2, label="smoothed model", zorder=4)
ax2.axhline(baseline, color="0.3", lw=0.8, ls="--", alpha=0.7)
ax2.set_xlim(-0.15, 0.15)
ax2.set_xlabel("Phase (cycles)")
ax2.set_ylabel("Normalized flux")
title_r = f" → Rₚ/R★={rp_rs:.3f}"
if rstar and depth > 0:
    title_r += f" ≈ {rp_re:.1f} R⊕"
ax2.set_title(f"{TARGET} folded (BLS P={period.value:.4f} d) — depth {depth_ppm:.0f} ppm{title_r}")
ax2.legend(loc="lower right", fontsize=8)
plt.tight_layout()
plt.savefig("wasp18_binned_model.png", dpi=150)

print("\nSaved wasp18_bls.png")
print("Saved wasp18_binned_model.png")
