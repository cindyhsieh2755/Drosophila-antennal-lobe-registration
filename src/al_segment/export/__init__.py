"""Write indexed Fiji stacks, quantitative checks and optional editable ROIs."""

import csv
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import tifffile as tf
from PIL import Image
from scipy import ndimage as nd

from ..atlas import labels
from ..geometry import boundary, quality


def rois(home, a, table, out, stem):
    home = Path(home).expanduser().resolve()
    jars = sorted((home / "jars").glob("ij-1*.jar"))
    if not jars:
        raise ValueError("Point --fiji at the directory containing jars/ij-1*.jar")
    compiler = "javac.exe" if os.name == "nt" else "javac"
    javac = next((home / "java").rglob(compiler), None) or shutil.which("javac")
    if not javac:
        raise ValueError("ROI export requires a JDK (11 or later)")
    java = Path(javac).with_name("java.exe" if os.name == "nt" else "java")
    jar = jars[-1].resolve()
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        a.tofile(p / "labels.raw")
        shutil.copyfile(table, p / "centroids.csv")
        subprocess.run(
            [javac, "-cp", jar, "-d", p, Path(__file__).with_name("ALBatchROIs.java")],
            cwd=p,
            check=True,
        )
        subprocess.run(
            [
                java,
                "-Djava.awt.headless=true",
                "-cp",
                os.pathsep.join(map(str, [jar, p])),
                "ALBatchROIs",
                *map(str, a.shape[::-1]),
            ],
            cwd=p,
            check=True,
        )
        for key in ("surfaces", "centroids"):
            shutil.copyfile(p / f"{key}.zip", out / f"{key}_{stem}.zip")


def _fiji_guide(stem, report):
    """Describe the actual input and editable output without exposing local paths."""
    source = report["input"]
    channel = report.get("channel")
    if channel is None:
        pairing = f"Select the original grayscale stack {source}."
    else:
        pairing = (
            f"Use channel {channel} (one-based) of {source}.\n"
            "   For multichannel data, use Image > Color > Split Channels in Fiji,\n"
            "   then save that channel as a separate grayscale TIFF and select it."
        )
    flags = ", ".join(report["review"]) or "None flagged. Still inspect all slices."
    return f"""AL-segment | Fiji review and manual correction

Filled labels     labels_{stem}.tif
Source image      {source}
Image side        {report["side"]}
Review flags      {flags}

Open the result
1. Copy Glomerulus_Editor.jar from the release's fiji_plugin folder into
   Fiji's plugins folder and restart Fiji. Keep only one copy.
2. Choose Plugins > Fly Brain > Glomerulus Editor.
   Open labels_{stem}.tif (filled 8-bit labels).
   The surface TIFF and ROI ZIPs cannot replace the filled labels.
3. Pair the mask with the raw fluorescence TIFF.
   {pairing}
   Check the specimen, orientation, dimensions and Z order. Both stacks
   must have one channel and one time point.
4. Enable "Use the 58 HemibrainR glomerulus names". Keep
   centroids_{stem}.csv beside the labels for automatic recognition.

Inspect before measuring
- In preview.png the top row shows fluorescence and the lower row shows
  the same five slices with boundaries. See qc.json for the review flags.
- Use Navigate / zoom, Show outlines and Show names. Select the orange
  Target and click Go to target to find its largest cross-section.
- Scroll through Z in either window. The synchronized Reference window
  shows only the target. Clear Reference outline for fluorescence alone.
- Look for dark interfaces, missing slices, merged or split structures
  and labels outside the lobe. Inspect posterior and medial areas closely.

Correct and save
- Use the editor brush on one slice at a time. Check the cyan Neighbor.
  Grow target expands into background or a selected neighbor. Select
  Background to protect all other labels. Automatic can affect other IDs.
- Shrink target clears pixels to background. Give to neighbor transfers
  pixels directly to the neighbor. Check the result with Undo and Redo.
- Interpolate Missing Slices fills internal gaps between labeled slices.
  Review the preview and affected labels before applying changes.
- Save revision creates a new folder such as manual_001 with corrected
  labels, surface ROIs and centroids. Save As lets you choose names.
  Reopen the revised label TIFF to continue. The original preview and
  qc.json still describe the automated result.
"""


def save(out, stem, im, a, spacing, report, fiji):
    lut = np.zeros((256, 3), dtype="uint8")
    table = out / f"centroids_{stem}.csv"
    boxes = nd.find_objects(a)
    with table.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "id",
                "name",
                "x",
                "y",
                "z",
                "slice",
                "marker_x",
                "marker_y",
                "color",
                "voxels",
                "volume_um3",
                "boundary",
                "core",
                "contrast",
                "components",
            ]
        )
        for i, row in enumerate(labels(), 1):
            lut[i] = list(bytes.fromhex(row["color"][1:]))
            sl = boxes[i - 1]
            m = a[sl] == i
            pts = np.argwhere(m) + [s.start for s in sl]
            c = pts.mean(0)
            z, y, x = pts[np.linalg.norm((pts - c) * spacing, axis=1).argmin()]
            b, core, contrast = quality(m, im[sl])
            components = nd.label(m)[1]
            if components > 1 or not contrast > 0:
                report["review"].append(row["name"])
            w.writerow(
                [
                    i,
                    row["name"],
                    *c[::-1],
                    z + 1,
                    x,
                    y,
                    row["color"],
                    len(pts),
                    len(pts) * spacing.prod(),
                    b,
                    core,
                    contrast,
                    components,
                ]
            )
    edges = boundary(a)
    for key, data in [("labels", a), ("surfaces", a * edges)]:
        tf.imwrite(
            out / f"{key}_{stem}.tif",
            data,
            imagej=True,
            colormap=lut.T.astype("uint16") * 257,
            resolution=(1 / spacing[2], 1 / spacing[1]),
            metadata=dict(axes="ZYX", spacing=float(spacing[0]), unit="micron"),
        )
    planes = np.flatnonzero(a.any(axis=(1, 2)))
    idx = np.linspace(planes[0], planes[-1], 7).round().astype(int)[1:-1]
    report["preview_slices"] = (idx + 1).tolist()
    gray = np.clip(
        im[idx].astype(float) * 255 / max(float(np.percentile(im[a > 0], 99.8)), 1e-10),
        0,
        255,
    ).astype("uint8")
    rgb = np.repeat(gray[..., None], 3, axis=-1)
    overlay = np.where(edges[idx, ..., None], lut[a[idx]], rgb)
    Image.fromarray(np.vstack([np.hstack(rgb), np.hstack(overlay)])).save(
        out / "preview.png"
    )
    (out / "qc.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    (out / "README.txt").write_text(_fiji_guide(stem, report), encoding="utf-8")
    if fiji:
        rois(fiji, a, table, out, stem)
