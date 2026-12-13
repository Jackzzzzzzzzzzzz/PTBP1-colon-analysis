"""Display the original H&E PNGs in full-resolution Visium coordinates.

he_registration.tsv contains image dimensions, high-resolution scale and
spot diameter recorded for each section in the archived Visium geometry. A separate
audit checks the matching spot coordinates and H&E orientation.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

HE = Path("data/spatial/he")
GEOMETRY = Path("data/spatial/visium_geometry.tsv")
REGISTRATION = pd.read_table("metadata/he_registration.tsv").set_index("sample_id", verify_integrity=True)


def validate_frame(frame, sid, image):
    """Check that the image and scaled spot centers share a pixel frame."""
    r = REGISTRATION.loc[sid]
    if image.size != (r.width, r.height):
        raise ValueError(f"Expected original {int(r.width)} by {int(r.height)} PNG for {sid}.")
    pixels = frame[["original_coord_x", "original_coord_y"]].to_numpy() * r.tissue_hires_scalef
    if not (r.tissue_hires_scalef > 0 and np.all((pixels >= 0) & (pixels < image.size))):
        raise ValueError(f"Invalid image scale or out-of-bounds coordinates for {sid}.")
    return r.tissue_hires_scalef


def draw_he(ax, frame, alpha=1.0):
    """Underlay one section. Archived x grows rightward, y downward."""
    sid, = frame.sample_id.unique()
    path = HE / f"{sid}.png"
    if not path.exists():
        return False
    with Image.open(path) as im:
        width, height = im.size
        s = validate_frame(frame, sid, im)
        ax.imshow(np.asarray(im), extent=(0, width/s, height/s, 0), origin="upper",
                  alpha=alpha, interpolation="antialiased")
    x, y = frame.original_coord_x, frame.original_coord_y
    ax.set_xlim(max(0, x.min()-85), min(width/s, x.max()+85))
    ax.set_ylim(min(height/s, y.max()+85), max(0, y.min()-85))
    return True


def check_geometry(xy):
    """Match the epithelial subset to the whole-tissue archive by sample and barcode."""
    g = pd.read_table(GEOMETRY).rename(columns={"spot_id": "cell"})
    matched = g.merge(xy, on=["sample_id", "cell"], how="left", validate="1:1")
    known = matched[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()
    observed = matched[["original_coord_x", "original_coord_y"]].to_numpy()
    if len(g) != 18505 or set(g.sample_id) != set(REGISTRATION.index):
        raise ValueError("Expected the archived 18,505 epithelial spots across all 15 sections.")
    if not np.allclose(known, observed, atol=1e-6, rtol=0):
        raise ValueError("Spot coordinates differ between the two archives.")
    for key in ("tissue_hires_scalef", "spot_diameter_fullres"):
        recorded = matched.sample_id.map(REGISTRATION[key])
        if not np.allclose(recorded, matched[key], atol=1e-10, rtol=0):
            raise ValueError(f"{key} differs from visium_geometry.tsv.")
    print(f"Matched {len(g):,} epithelial spots. Maximum absolute coordinate difference "
          f"{np.abs(known - observed).max():.6g} pixels.")


def audit():
    """Verify geometry independently of expression and compare normal and swapped axes."""
    from scipy.ndimage import map_coordinates, uniform_filter

    xy = pd.read_table("data/lymphoid/tissue_xy.tsv")
    if len(xy) != 27638 or not xy.cell.is_unique or set(xy.sample_id) != set(REGISTRATION.index):
        raise ValueError("Expected the 27,638 unique tissue spots across 15 sections.")
    if GEOMETRY.exists():
        check_geometry(xy)
    else:
        print(f"{GEOMETRY} absent. Checking images with the stored section scales.")
    covered = total = 0
    for sid, frame in xy.groupby("sample_id"):
        path = HE / f"{sid}.png"
        if not path.exists():
            print(f"{sid}  no image supplied")
            continue
        r = REGISTRATION.loc[sid]
        with Image.open(path) as image:
            s = validate_frame(frame, sid, image)
            green = np.asarray(image)[:, :, 1]
            stain = uniform_filter((green < 192).astype("float32"), size=12)
        # Image arrays are indexed by row then column. Stain is a display
        # check only and never changes the recorded scale or any spot label.
        coords = frame[["original_coord_y", "original_coord_x"]].to_numpy().T * s
        chosen = map_coordinates(stain, coords, order=1)
        swapped = map_coordinates(stain, coords[::-1], order=1)
        coverage = (chosen > .15).mean()
        print(f"{sid}  scale {s:.8f}  stain {chosen.mean():.3f}  "
              f"swapped {swapped.mean():.3f}  coverage {coverage:.1%}")
        actual = [chosen.mean(), swapped.mean(), coverage]
        if not np.allclose(actual, [r.stain, r.swapped, r.coverage], atol=.002, rtol=0):
            raise ValueError(f"H&E alignment differs from the reference for {sid}.")
        total += len(frame)
        covered += int((chosen > .15).sum())
    if total:
        print(f"Local stain at {covered:,} of {total:,} plotted tissue spots.")


if __name__ == "__main__":
    audit()
