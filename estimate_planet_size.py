"""Pi Mensae c: fold on the known period, measure the depth, estimate the size."""

import lightkurve as lk
import numpy as np

from transit_tools import (drop_flares, flatten_around_transit, days_from_transit,
                           measure_depth, planet_radius, plot_fold)

PERIOD = 6.2679                      # days
T0 = 2458325.504 - 2457000.0         # Huang et al. 2018, in TESS days (BTJD)
DURATION = 2.96 / 24                 # days, first to last contact
STAR_RADIUS = 1.10                   # solar radii


def main():
    found = lk.search_lightcurve("Pi Mensae", mission="TESS", author="SPOC", exptime=120)
    lc = drop_flares(found[0].download())
    flat = flatten_around_transit(lc, PERIOD, T0, DURATION)
    time, flux = np.asarray(flat.time.value, float), np.asarray(flat.flux.value, float)
    depth, err = measure_depth(time, flux, PERIOD, T0, DURATION)
    if depth <= 0:
        raise SystemExit("No dip at the expected time. Check the period and T0.")
    size, size_err = planet_radius(depth, err, STAR_RADIUS)
    print(f"Depth: {1e6 * depth:.0f} +/- {1e6 * err:.0f} ppm")
    print(f"Planet radius: {size:.2f} +/- {size_err:.2f} Earth radii (published: about 2)")
    plot_fold("pi_mensae_fold.png", f"Pi Mensae c: {1e6 * depth:.0f} ppm deep, about {size:.1f} Earth radii",
              days_from_transit(time, PERIOD, T0), flux, DURATION, depth)


if __name__ == "__main__":
    main()
