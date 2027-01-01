"""Offline atlas and portable triangle/voxel intersection."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def verify():
    meta = json.loads((HERE / "manifest.json").read_text())
    for name, checksum in meta["files"].items():
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Damaged atlas resource: {name}")
    return meta


def labels():
    with (HERE / "glomeruli.csv").open() as f:
        return list(csv.DictReader(f))


def load():
    verify()
    with np.load(HERE / "template.npz", allow_pickle=False) as z:
        return dict(z)


def shell_center(triangles):
    """Separating-axis test for unit XYZ voxel cubes, in bounded triangle blocks."""
    hits = []
    for start in range(0, len(triangles), 2048):
        tri = triangles[start : start + 2048]
        lo = np.ceil(tri.min(1) - 0.5).astype(int)
        lengths = np.floor(tri.max(1) + 0.5).astype(int) - lo + 1
        count = lengths.prod(1)
        index = np.repeat(np.arange(len(tri)), count)
        local = np.arange(len(index)) - np.repeat(count.cumsum() - count, count)
        nx, ny, _ = lengths[index].T
        pts = lo[index] + np.column_stack(
            (local % nx, local // nx % ny, local // (nx * ny))
        )
        edges = np.roll(tri, -1, axis=1) - tri
        normal = np.cross(edges[:, 0], edges[:, 1])
        axes = np.concatenate(
            [normal[:, None], np.cross(edges[:, :, None], np.eye(3)).reshape(-1, 9, 3)],
            axis=1,
        )
        r = np.abs(axes).sum(2) * 0.5 + 1.0e-9
        proj = tri @ axes.transpose(0, 2, 1)
        p = np.einsum("ijk,ik->ij", axes[index], pts)
        ok = ((p >= (proj.min(1) - r)[index]) & (p <= (proj.max(1) + r)[index])).all(1)
        hits.append(pts[ok])
    return np.unique(np.vstack(hits), axis=0).mean(0)


def fitted_table(vertices, faces):
    rows = labels()
    for i, row in enumerate(rows, 1):
        tri = vertices[faces[faces[:, 0] == i, 1:]]
        row.update(zip("xyz", shell_center(tri)))
    return rows
