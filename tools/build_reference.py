"""Build a versioned offline registration template from authorized project inputs."""

import argparse
import colorsys
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import tifffile as tf

from al_segment.geometry import SHAPE
from al_segment.registration import crop, feature, gaussian


def display_color(label_id):
    """Spread successive IDs around the hue circle with three brightness bands."""
    hue = (0.042 + (label_id - 1) * 0.61803398875) % 1
    saturation, value = [(0.84, 1.0), (0.53, 0.99), (0.94, 0.76)][(label_id - 1) % 3]
    rgb = colorsys.hsv_to_rgb(hue, saturation, value)
    return "#" + bytes(round(255 * c) for c in rgb).hex()


def build(raw, distort, dest):
    ref = tf.imread(raw)
    mask = tf.imread(distort / "IS00127_reference_31manual.tif") > 0
    if ref.shape != SHAPE or mask.shape != SHAPE:
        raise ValueError("Unexpected reference grid")
    with np.load(
        distort / "HemibrainR_scaled_meshes_distort01.npz", allow_pickle=False
    ) as m:
        arrays = {k: m[k] for k in ["xyz", "faces_id_abc", "names"]}
    for step, s, n in [(5, 2.5, 4), (4, 1.45, 6), (3, 0.87, 9)]:
        zz, yy, xx = np.meshgrid(
            np.arange(8, 67, max(1, step // 2)),
            np.arange(6, 184, step),
            np.arange(10, 189, step),
            indexing="ij",
        )
        arrays[f"target{n}"] = np.ascontiguousarray(feature(ref, s)[:, zz, yy, xx])
        arrays[f"weight{n}"] = 0.025 + gaussian(mask[crop], 3)[zz, yy, xx]
    grid = np.s_[3:69, 2:189:2, 15:185:2]
    arrays["selection"] = mask[crop][grid]
    arrays["validation"] = gaussian(ref[crop], 0.6)[grid][arrays["selection"]]
    dest.mkdir(parents=True, exist_ok=True)
    with (distort / "HemibrainR_centroids_distort01.csv").open() as f:
        rows = list(csv.DictReader(f))
    with (dest / "glomeruli.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["id", "name", "color"])
        for i, r in enumerate(rows, 1):
            if r["name"] != arrays["names"][i - 1] or int(r["id"]) != i:
                raise ValueError("Label mapping mismatch")
            w.writerow([i, r["name"], display_color(i)])
    np.savez_compressed(dest / "template.npz", **arrays)
    meta = dict(
        version="IS00127-distort01-31manual",
        grid_zyx=SHAPE,
        reference_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
        files={
            k: hashlib.sha256((dest / k).read_bytes()).hexdigest()
            for k in ["template.npz", "glomeruli.csv"]
        },
    )
    (dest / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ["raw", "distort", "dest"]:
        ap.add_argument(arg, type=Path)
    args = ap.parse_args()
    build(args.raw, args.distort, args.dest)
