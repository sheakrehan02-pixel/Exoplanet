"""Search a star for a transit without being told the period, then measure it.

python pipeline_new_star.py            # WASP-18
python pipeline_new_star.py "TOI-270"
"""

import sys

import lightkurve as lk
import numpy as np

from transit_tools import (drop_flares, find_period, days_from_transit, measure_depth,
                           odd_even_check, planet_radius, plot_fold)


def main(target="WASP-18"):
    found = lk.search_lightcurve(target, mission="TESS", author="SPOC", exptime=120)
    if len(found) == 0:
        raise SystemExit(f"No two-minute TESS data found for {target}.")
    lc = drop_flares(found[0].download())
    (period, t0, duration), flat, bls = find_period(lc)
    time, flux = np.asarray(flat.time.value, float), np.asarray(flat.flux.value, float)
    depth, err = measure_depth(time, flux, period, t0, duration)
    if depth <= 0:
        raise SystemExit("The strongest signal is not a dip, so there is nothing to measure.")
    print(f"Period: {period:.4f} days   Search duration: {24 * duration:.1f} hours")
    print(f"Depth: {1e6 * depth:.0f} +/- {1e6 * err:.0f} ppm   Rp/R* = {np.sqrt(depth):.4f}")
    star = lc.meta.get("RADIUS")
    if star:
        size, size_err = planet_radius(depth, err, float(star))
        print(f"Radius: {size:.2f} +/- {size_err:.2f} Earth radii, if the star is {float(star):.2f} solar radii")
    try:
        odd, even, sigma = odd_even_check(time, flux, period, t0, duration)
        print(f"Odd and even transits: {1e6 * odd:.0f} and {1e6 * even:.0f} ppm, {sigma:.1f} sigma apart")
        if sigma > 3:
            print("  Warning: alternating depths can mean two stars, not a planet.")
    except ValueError:
        print("Too few transits to compare odd with even.")
    slug = target.lower().replace(" ", "").replace("-", "")
    ax = bls.plot(view="period")
    ax.set_title(f"{target}: strongest period {period:.4f} days")
    ax.figure.savefig(f"{slug}_bls.png", dpi=150)
    plot_fold(f"{slug}_fold.png", f"{target}: {1e6 * depth:.0f} ppm deep every {period:.4f} days",
              days_from_transit(time, period, t0), flux, duration, depth)


if __name__ == "__main__":
    main(*sys.argv[1:2])
