"""Map a user-supplied field of view to the registration grid."""

import warnings

import numpy as np
import tifffile as tf
from scipy import ndimage as nd

from .geometry import SHAPE, sp


def read(path, channel=None, voxel_size=None, mode="aligned"):
    with tf.TiffFile(path) as f:
        series = f.series[0]
        axes = series.axes
        im = series.asarray()
        if "C" in axes:
            axis = axes.index("C")
            if channel is None or not 1 <= channel <= im.shape[axis]:
                raise ValueError("Select a valid one-based --channel")
            im = im.take(channel - 1, axis)
            axes = axes.replace("C", "")
        elif channel not in (None, 1):
            raise ValueError("No channel axis")
        if axes not in ("ZYX", "QYX", "IYX") or min(im.shape) < 3:
            raise ValueError(f"Expected a single 3D ZYX stack, got {axes} {im.shape}")
        meta = f.imagej_metadata or {}
        if (
            voxel_size is None
            and meta.get("unit", "").lower() in ("micron", "microns", "um", "µm", "μm")
            and "spacing" in meta
        ):

            def pixel(axis):
                a, b = f.pages[0].tags[axis + "Resolution"].value
                return b / a

            voxel_size = (pixel("X"), pixel("Y"), meta["spacing"])
    if (
        im.dtype.kind not in "uif"
        or not np.isfinite(im).all()
        or im.min() < 0
        or im.min() == im.max()
    ):
        raise ValueError(
            "Expected finite, nonnegative fluorescence with intensity variation"
        )
    target = SHAPE if mode == "aligned" else (*SHAPE[:2], 200)
    if voxel_size is None:
        if im.shape != target:
            raise ValueError(
                "Supply --voxel-size X Y Z in microns for an uncalibrated custom grid"
            )
        warnings.warn("Assuming reference voxel spacing in microns")
        voxel_size = sp[::-1]
    spacing = np.asarray(voxel_size, dtype=float)[::-1]
    if spacing.shape != (3,) or not np.isfinite(spacing).all() or spacing.min() <= 0:
        raise ValueError("Invalid voxel size")
    if not np.allclose(spacing * im.shape, sp * target, rtol=0.1):
        warnings.warn(
            "Field of view differs by over 10%. Check anatomical alignment before using results."
        )
    return im, spacing


def resize(a, shape, order):
    if a.shape == tuple(shape):
        return a
    return nd.zoom(
        a, np.array(shape) / a.shape, order=order, mode="nearest", grid_mode=True
    )


def map_grid(a, side, mode, order=1):
    if side == "left":
        a = a[:, :, ::-1]
    if mode == "cropped":
        out = np.zeros(SHAPE, dtype=a.dtype)
        out[:, :, 185:385] = resize(a, (*SHAPE[:2], 200), order)
        return out
    return np.ascontiguousarray(resize(a, SHAPE, order))


def restore(a, shape, side, mode):
    if mode == "cropped":
        a = a[:, :, 185:385]
    a = resize(a, shape, 0)
    return np.ascontiguousarray(a[:, :, ::-1] if side == "left" else a)


def validate(a):
    if a.dtype.kind not in "iu" or not np.array_equal(np.unique(a), np.arange(59)):
        raise ValueError(
            "Expected background 0 and all atlas IDs 1 through 58. Check label mapping, orientation and resolution."
        )
