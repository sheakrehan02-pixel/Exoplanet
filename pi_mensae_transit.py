import matplotlib

matplotlib.use("Agg")

import lightkurve as lk
import matplotlib.pyplot as plt

print("Searching MAST for Pi Mensae TESS/SPOC light curves...")
search = lk.search_lightcurve("Pi Mensae", mission="TESS", author="SPOC")
print(search)

print(f"\nDownloading first result: {search[0].mission} {search[0].author} ...")
lc = search[0].download().remove_nans().remove_outliers()
print(f"Downloaded {len(lc)} cadences")

# Flatten out slow star wobble, keep the fast transit dips
lc = lc.flatten(window_length=401)
ax = lc.plot()
ax.set_title("Pi Mensae — TESS SPOC (flattened)")
plt.tight_layout()
plt.savefig("pi_mensae_lightcurve.png", dpi=150)
print(f"Saved pi_mensae_lightcurve.png ({len(lc)} cadences)")
