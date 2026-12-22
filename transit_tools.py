"""
Shared steps for finding and measuring a transit. Times are in days throughout.

flatten() removes slow brightness drift by fitting a smooth curve. If the
transit is part of that fit, the curve dips into it. That makes the transit
too shallow and leaves a false bump on each side. So the transit is hidden from
the fit first.
"""

import time

import numpy as np

R_SUN_TO_REARTH = 109.2


def days_from_transit(time, period, t0):
    """Time from the nearest transit center, in days. Negative is before it."""
    return (np.asarray(time, float) - t0 + 0.5 * period) % period - 0.5 * period


# TESS catalog numbers. Asking by number skips NASA's name lookup, which sometimes fails.
CATALOG = {"pi mensae": "TIC 261136679", "wasp-18": "TIC 100100827"}


def get_light_curve(star, search, waits=(5, 20, 60), sleep=time.sleep):
    """Download the first two-minute light curve of a star.

    NASA's archive (MAST) sometimes refuses a request that works a minute later,
    so this waits and tries again before giving up.
    """
    names = [n for n in (CATALOG.get(star.lower()), star) if n]
    error = None
    for wait in (*waits, None):
        for name in names:
            try:
                found = search(name, mission="TESS", author="SPOC", exptime=120)
                if len(found):
                    lc = found[0].download()
                    if lc is not None:
                        return lc
                error = None
            except Exception as e:  # astroquery, network and file errors all land here
                error = e
        if error is None:
            raise SystemExit(f"No two-minute TESS data found for {star}.")
        if wait is not None:
            print(f"NASA's archive did not answer. Trying again in {wait} seconds.")
            sleep(wait)
    raise SystemExit(
        f"NASA's archive is not answering ({type(error).__name__}). Nothing is wrong on your "
        "computer. Try again in an hour. Status: https://archive.stsci.edu"
    )


def drop_flares(lc):
    """Remove upward spikes only. Clipping downward could delete a real transit."""
    return lc.remove_nans().remove_outliers(sigma_lower=float("inf"), sigma_upper=5)


def flatten_around_transit(lc, period, t0, duration, window_length=401):
    hidden = np.abs(days_from_transit(lc.time.value, period, t0)) < 0.75 * duration
    return lc.flatten(window_length=window_length, mask=hidden)


def find_period(lc, minimum=0.5, maximum=10.0):
    """Box search in two passes: a rough look, then again with the transit protected."""
    flat = lc.flatten(window_length=401)
    for _ in range(2):
        bls = flat.to_periodogram(method="bls", minimum_period=minimum, maximum_period=maximum, frequency_factor=5)
        found = (
            float(bls.period_at_max_power.value),
            float(bls.transit_time_at_max_power.value),
            float(bls.duration_at_max_power.value),
        )
        flat = flatten_around_transit(lc, *found)
    return found, flat, bls


def _median_and_error(y):
    return np.median(y), 1.253 * np.std(y) / np.sqrt(len(y))


def measure_depth(time, flux, period, t0, duration, keep=None):
    """
    Depth from the middle half of the transit, against the star just outside it.
    Returns (depth, error). The error counts random scatter only.
    """
    x = np.abs(days_from_transit(time, period, t0))
    flux = np.asarray(flux, float)
    good = np.isfinite(flux) if keep is None else np.isfinite(flux) & keep
    inside = good & (x < 0.25 * duration)
    outside = good & (x > 0.75 * duration) & (x < 2.0 * duration)
    if inside.sum() < 5 or outside.sum() < 5:
        raise ValueError("not enough points in or near the transit")
    low, low_err = _median_and_error(flux[inside])
    base, base_err = _median_and_error(flux[outside])
    return (base - low) / base, float(np.hypot(low_err, base_err) / base)


def odd_even_check(time, flux, period, t0, duration):
    """
    Compare every other transit. Two stars eclipsing each other often give
    alternating depths. Returns the difference in units of its error.
    """
    number = np.round((np.asarray(time, float) - t0) / period).astype(int)
    odd, odd_err = measure_depth(time, flux, period, t0, duration, number % 2 == 1)
    even, even_err = measure_depth(time, flux, period, t0, duration, number % 2 == 0)
    return odd, even, abs(odd - even) / np.hypot(odd_err, even_err)


def planet_radius(depth, depth_err, star_radius):
    """Radius in Earth radii. The error ignores uncertainty in the star's size."""
    ratio = np.sqrt(depth)
    return ratio * star_radius * R_SUN_TO_REARTH, 0.5 * depth_err / ratio * star_radius * R_SUN_TO_REARTH


def bin_fold(x, flux, half_width, bins=60):
    edges = np.linspace(-half_width, half_width, bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    mid, err = np.full(bins, np.nan), np.full(bins, np.nan)
    for i in range(bins):
        y = flux[(x >= edges[i]) & (x < edges[i + 1])]
        if len(y) >= 3:
            mid[i], err[i] = _median_and_error(y)
    return centers, mid, err


def plot_fold(path, title, x, flux, duration, depth):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    span = 2.5 * duration
    centers, mid, err = bin_fold(x, flux, span)
    near = np.abs(x) < span
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(24 * x[near], 1e6 * (flux[near] - 1), ".", ms=1.5, alpha=0.25, color="0.55", label="each measurement")
    ax.errorbar(24 * centers, 1e6 * (mid - 1), yerr=1e6 * err, fmt="o", ms=4, color="#1f5f8b", label="binned")
    ax.axhline(0, color="0.3", lw=0.8, ls="--")
    ax.plot([-6 * duration, 6 * duration], [-1e6 * depth] * 2, color="#c8553d", lw=2, label="measured depth")
    low = np.nanmin(mid) - 1
    ax.set_ylim(1e6 * (2.2 * low), 1e6 * (-1.2 * low))
    ax.set(xlabel="Hours from mid-transit", ylabel="Brightness change (ppm)", title=title)
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
