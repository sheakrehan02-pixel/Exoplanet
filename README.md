# Exoplanet Transit Recovery

Pull real TESS light curves with [Lightkurve](https://docs.lightkurve.org/), flatten the stellar drift, fold on period, and recover a planet's size from transit depth — the same geometry TESS uses: **depth ≈ (Rₚ / R★)²**.

This is a research-flavored demo of the pipeline, not a paper. Start with a confirmed planet so you know there is a signal, then point the same code at something you have not already decided is real.

## What it does

1. **Download** TESS SPOC photometry from MAST for a named star
2. **Clean** — remove NaNs/outliers, then `flatten()` so slow stellar brightness drift does not drown a ~100–300 ppm transit
3. **Fold** on orbital period (known epoch, or BLS for a blind recovery)
4. **Measure depth** → √depth → Rₚ/R★ → Rₚ in Earth radii
5. **Bin + smooth** so the folded U-shaped dip is unmistakable

### Why `flatten()` matters

Raw stars wander in brightness over days. A super-Earth transit can be a few hundred parts per million — smaller than that slow drift. Skip flatten and the dip disappears into the wobble. Keep it, and the transit stays as a short, sharp notch.

## Recovered signal: WASP-18 b

Blind **Box Least Squares** on TESS Sector 02 recovered:

| Quantity | Value |
| --- | --- |
| Period | **0.9416 days** |
| Depth | ~10,300 ppm (~1.0%) |
| Rₚ / R★ | 0.102 |
| Rₚ | ~15 R⊕ (~1.3 Rⱼ) |

That period matches the known hot Jupiter. The folded, binned transit:

![WASP-18 folded transit — BLS P=0.9416 d](wasp18_binned_model.png)

BLS periodogram peak:

![WASP-18 BLS periodogram](wasp18_bls.png)

## Calibration target: Pi Mensae c

First run used a confirmed super-Earth (~6.27 d, ~300 ppm in the literature) so the pipeline had a known answer to aim at.

Folded depth measurement → **202 ppm** → Rₚ/R★ ≈ **0.014** → **~1.7 R⊕** (literature ~2 R⊕; one sector + flatten underestimates a bit):

![Pi Mensae c folded transit with depth](pi_mensae_folded_depth.png)

Binned fold + smoothed model:

![Pi Mensae c binned + smoothed](pi_mensae_binned_model.png)

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Confirmed shallow transit (Pi Mensae c)
python pi_mensae_transit.py
python estimate_planet_size.py
python bin_and_model.py

# Blind period recovery on a deep hot Jupiter (WASP-18)
python pipeline_new_star.py
```

Needs network access the first time (MAST download). Lightkurve caches products under `~/.lightkurve/cache`.

## Scripts

| Script | Role |
| --- | --- |
| `pi_mensae_transit.py` | Download Sector 01, flatten, plot raw-ish time series |
| `estimate_planet_size.py` | Fold on known P, measure depth → planet size |
| `bin_and_model.py` | Bin the fold and overlay a smoothed model |
| `pipeline_new_star.py` | Full pipeline on WASP-18 with BLS period search |

Change `TARGET` in `pipeline_new_star.py` to point at another star.

## Next move: a TOI you have not confirmed

Once Pi Mensae and WASP-18 feel easy, the addictive step is a **TOI** (TESS Object of Interest) that is still only a *candidate*. Same pipeline — download, flatten, BLS, fold, depth — but you genuinely do not know whether the dip is a planet or a false alarm (eclipsing binary, systematics, odd/even depth mismatch, etc.). That is where the work starts looking like real vetting instead of a tutorial with the answer key.

## Stack

- [lightkurve](https://docs.lightkurve.org/) — NASA-adjacent TESS/Kepler tooling
- matplotlib, numpy, scipy
