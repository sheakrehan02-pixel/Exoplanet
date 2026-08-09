"""
Fold Pi Mensae on the known period and estimate planet size from transit depth.

depth ≈ (R_planet / R_star)²
"""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import lightkurve as lk
import matplotlib.pyplot as plt

PERIOD_DAYS = 6.2679  # Pi Mensae c
# Discovery transit epoch (Huang et al. 2018): BJD 2458325.504 → BTJD
EPOCH_BTJD = 2458325.504 - 2457000.0
# Solar-type host; literature R_star ≈ 1.1 R_sun
R_STAR_RSUN = 1.10
R_SUN_TO_REARTH = 109.2

print("Searching MAST for Pi Mensae TESS/SPOC...")
search = lk.search_lightcurve("Pi Mensae", mission="TESS", author="SPOC", exptime=120)
lc = search[0].download().remove_nans().remove_outliers().flatten(window_length=401)
print(f"Using {search[0].mission}: {len(lc)} cadences")
print(f"Folding on P={PERIOD_DAYS} d, epoch BTJD={EPOCH_BTJD:.4f}")

folded = lc.fold(period=PERIOD_DAYS, epoch_time=EPOCH_BTJD)
phase = np.asarray(folded.phase.value, dtype=float)  # cycles, -0.5 .. 0.5
flux = np.asarray(folded.flux.value, dtype=float)

# Out-of-transit baseline: |phase| > 0.05 cycles
oot = np.abs(phase) > 0.05
# In-transit core: |phase| < 0.008 cycles (~1.2 h) — flat-bottom region
inn = np.abs(phase) < 0.008

baseline = np.nanmedian(flux[oot])
in_transit = np.nanmedian(flux[inn])
depth = (baseline - in_transit) / baseline
depth_ppm = depth * 1e6

if depth <= 0:
    raise SystemExit(
        f"No dip at phase 0 (depth={depth_ppm:.0f} ppm). Check epoch centering."
    )

rp_rs = np.sqrt(depth)
rp_rearth = rp_rs * R_STAR_RSUN * R_SUN_TO_REARTH

print("\n--- Transit depth → planet size ---")
print(f"OOT points / in-transit points: {oot.sum()} / {inn.sum()}")
print(f"Baseline (OOT median):     {baseline:.6f}")
print(f"In-transit median:         {in_transit:.6f}")
print(f"Depth:                     {depth_ppm:.0f} ppm  ({depth * 100:.4f}%)")
print(f"R_p / R_star = √depth:     {rp_rs:.4f}  ({rp_rs * 100:.2f}% of stellar radius)")
print(f"R_p (R_star={R_STAR_RSUN} R_sun): {rp_rearth:.2f} R_earth")
print("Literature check: ~300 ppm, ~2.0 R_earth")

fig, ax = plt.subplots(figsize=(9, 4.5))
ax.plot(phase, flux, ".", markersize=1.5, alpha=0.35, color="0.4", label="folded cadences")
ax.axhline(baseline, color="C0", lw=1, alpha=0.8, label=f"OOT baseline = {baseline:.5f}")
ax.axhline(in_transit, color="C3", lw=1, alpha=0.8, label=f"in-transit = {in_transit:.5f}")
ax.axvspan(-0.008, 0.008, color="C3", alpha=0.12, label="depth window")
ax.set_xlabel("Phase (cycles)")
ax.set_ylabel("Normalized flux")
ax.set_title(
    f"Pi Mensae c folded (P={PERIOD_DAYS} d) — depth {depth_ppm:.0f} ppm → "
    f"Rₚ/R★={rp_rs:.4f} ≈ {rp_rearth:.1f} R⊕"
)
ax.set_xlim(-0.15, 0.15)
ax.legend(loc="lower right", fontsize=8)
plt.tight_layout()
plt.savefig("pi_mensae_folded_depth.png", dpi=150)
print("\nSaved pi_mensae_folded_depth.png")
