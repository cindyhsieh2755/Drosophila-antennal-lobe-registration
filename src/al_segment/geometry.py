import numpy as np
from scipy import ndimage as nd

sp = np.array([1.0, 1 / 1.927093, 1 / 1.927093])
cross = nd.generate_binary_structure(3, 1)


def blur(a, s):
    return nd.gaussian_filter(a.astype("f", copy=False), s / sp)


def boundary(a):
    return (a > 0) & (
        nd.minimum_filter(a, footprint=cross) != nd.maximum_filter(a, footprint=cross)
    )


def quality(m, im):
    core = nd.binary_erosion(m)
    b = float(im[m & ~core].mean())
    c = float(im[core].mean()) if core.any() else float("nan")
    return b, c, c - b


SHAPE = (70, 189, 403)
