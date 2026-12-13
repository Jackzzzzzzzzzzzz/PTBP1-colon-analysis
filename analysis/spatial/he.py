"""Render original H&E PNGs in the coordinate system of tissue_xy.tsv.

Only the chart axes change. Image registration is approximate and affects
visualization only. For a calibration check run this file with SciPy installed.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

HE = Path("data/spatial/he")
REGISTRATION = pd.read_table("metadata/he_registration.tsv").set_index("sample_id")


def draw_he(ax, frame, alpha=1.0):
    """Underlay one section. Archived x grows rightward, y downward."""
    sid, = frame.sample_id.unique()
    path = HE / f"{sid}.png"
    if not path.exists():
        return False
    r = REGISTRATION.loc[sid]
    with Image.open(path) as im:
        width, height = im.size
        if im.size != (r.width, r.height):
            raise ValueError(f"Expected original {int(r.width)} by {int(r.height)} image for {sid}")
        s = max(width, height) / r.estimated_extent
        ax.imshow(np.asarray(im), extent=(0, width/s, height/s, 0), origin="upper",
                  alpha=alpha, interpolation="antialiased")
    x, y = frame.original_coord_x, frame.original_coord_y
    ax.set_xlim(max(0, x.min()-85), min(width/s, x.max()+85))
    ax.set_ylim(min(height/s, y.max()+85), max(0, y.min()-85))
    return True


def audit():
    """Recompute the stain alignment scores without using expression or labels."""
    from scipy.ndimage import map_coordinates, uniform_filter

    xy = pd.read_table("data/lymphoid/tissue_xy.tsv")
    for sid, frame in xy.groupby("sample_id"):
        path = HE / f"{sid}.png"
        if not path.exists():
            continue
        r = REGISTRATION.loc[sid]
        with Image.open(path) as image:
            # Fraction of stained pixels in a 12 x 12 window around a spot.
            green = np.asarray(image)[:, :, 1]
            stain = uniform_filter((green < 192).astype("float32"), size=12)
        coords = frame[["original_coord_y", "original_coord_x"]].to_numpy().T
        candidates = np.arange(2000, 2451)
        projected = coords[:, None, :] * 2000 / candidates[None, :, None]
        overlap = map_coordinates(stain, projected, order=1)
        estimate = candidates[overlap.mean(axis=1).argmax()]
        chosen = overlap[r.estimated_extent - 2000]
        swapped = map_coordinates(stain, coords[::-1] * 2000 / r.estimated_extent, order=1)
        print(f"{sid}  stain estimate {estimate}  used {r.estimated_extent}  "
              f"stain {chosen.mean():.3f}  swapped {swapped.mean():.3f}  "
              f"coverage {(chosen > .15).mean():.1%}")
        if abs(estimate-r.stain_estimate) > 1 or abs(chosen.mean()-r.stain) > .002:
            raise ValueError(f"Image registration audit failed for {sid}.")


if __name__ == "__main__":
    audit()
