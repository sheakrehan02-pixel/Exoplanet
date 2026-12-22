# Exoplanet Transit Recovery

When a planet crosses its star, the star dims by about the square of the size ratio: `depth ≈ (Rp / R★)²`. This project downloads real TESS light curves with [Lightkurve](https://docs.lightkurve.org/), finds that dip, and turns it into a planet size.

## The bug that made a planet look too small

The first version measured Pi Mensae c at 202 ppm, about 1.7 Earth radii. Published values are near 300 ppm and 2 Earth radii. I put that down to having one sector of data. The real cause was in the code.

![First version of the Pi Mensae c fold, with false bumps on both sides of the transit](pi_mensae_binned_model.png)

*From the first version. The axis says cycles but is really days.*

1. **The drift removal was bending around the transit.** `flatten()` fits a smooth curve to the star and divides it out. With the transit left in, the curve dips into it. That fills in the transit and leaves the bumps visible at ±0.07 above. The transit is now hidden from the fit.
2. **Phase was in days, not cycles.** Lightkurve returns days unless told otherwise. The code treated them as cycles, so its "outside the transit" region included the transit's own edges.

To check the diagnosis, I hid a planet with a known depth in fake starlight:

| Method | Measured | True |
|---|---:|---:|
| First version | 171 ppm | about 300 ppm |
| Now | 299 ppm | about 300 ppm |

**The corrected code has been tested on simulated stars but not yet rerun on the real TESS data.** The size above will be updated once it has.

## WASP-18 b, found without being told the period

The first version's blind search found a period of 0.9416 days, matching the known hot Jupiter, with a depth of about 10,300 ppm. That run used the old measuring code too, so its depth and the axis label below need the same rerun.

![WASP-18 fold from the first version](wasp18_binned_model.png)

## Run it

Needs Python 3.12 or later.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python estimate_planet_size.py            # Pi Mensae c, known period
python pipeline_new_star.py               # WASP-18, blind search
python pipeline_new_star.py "TOI-270"     # any star with two-minute TESS data
pytest -q
```

The first run needs the internet to download data from MAST.

## What the pipeline does

1. Remove upward spikes only, since clipping downward could delete a transit.
2. Search for a repeating box-shaped dip, hide it, flatten again, and search once more.
3. Measure depth from the middle of the transit against the star just outside it.
4. Compare odd and even transits. Alternating depths can mean two stars eclipsing each other.

## Limits

- Error bars count random scatter only. They leave out leftover drift and uncertainty in the star's size.
- Depth ignores limb darkening, which makes the center of a transit slightly deeper than the size ratio alone.
- Passing the odd-even check does not prove something is a planet.

## Files

- `transit_tools.py`: shared cleaning, searching and measuring steps
- `estimate_planet_size.py`: Pi Mensae c
- `pipeline_new_star.py`: blind search on any star
- `pi_mensae_transit.py`: plots the light curve
- `tests/`: hides fake planets and checks that they are found
