import numpy as np
import torch as t
from scipy import ndimage as nd
from scipy.optimize import minimize

from ..geometry import SHAPE
from ..geometry import sp as spacing

sp = spacing[::-1]
crop = np.s_[:, :, 185:385]
offset = np.array([185, 0, 0])
extent = (np.array([200, SHAPE[1], SHAPE[0]]) - 1) * sp


def tensor(a):
    return t.as_tensor(np.ascontiguousarray(a), dtype=t.float32)


# Cubic B-spline coefficients are shared by every structure.
def weights(x, n):
    u = x[:, None] * (n - 3) + 1 - np.arange(n)
    d = abs(u)
    return tensor(
        np.where(d < 1, 2 / 3 - d * d + d**3 / 2, np.maximum(2 - d, 0) ** 3 / 6)
    )


def basis(ax, size):
    return [weights(x * sp[i] / extent[i], size[i]) for i, x in enumerate(ax)]


def field(B, c):
    x, y, z = B
    return t.einsum(
        "zk,ykij->zyij",
        z,
        t.einsum("yl,xklj->ykxj", y, t.einsum("xi,ilkj->xklj", x, c)),
    )


def sample(P, c):
    out = []
    for p in np.array_split(P, 32):
        x, y, z = basis((p - offset).T, c.shape)
        out.append(t.einsum("ni,nk,nl,ilkj->nj", x, z, y, c).numpy())
    return np.vstack(out)


def gaussian(im, s):
    return nd.gaussian_filter(im.astype("f"), s / sp[::-1])


def feature(im, s):
    v = gaussian(im[crop], s)
    avg = gaussian(v, 5)
    norm = np.percentile(v[::2, ::3, ::3], 95)
    if norm <= 0:
        raise ValueError("Insufficient signal in registration field")
    return np.stack([v / norm, (v - avg) / norm])


def register(im, atlas):
    orig = atlas["xyz"]
    coeffs = []
    for step, s, n, steps in [(5, 2.5, 4, 28), (4, 1.45, 6, 36), (3, 0.87, 9, 38)]:
        ax = [
            np.arange(10, 189, step),
            np.arange(6, 184, step),
            np.arange(8, 67, max(1, step // 2)),
        ]
        size = (n, n - 1, n, 3)
        B = basis(ax, size)
        zz, yy, xx = np.meshgrid(*ax[::-1], indexing="ij")
        grid = np.stack([xx, yy, zz], -1)
        prev = sum((field(basis(ax, c.shape), c) for c in coeffs), t.zeros(grid.shape))
        basegrid = tensor(grid * sp) + prev
        features = tensor(feature(im, s))[None]
        target = tensor(atlas[f"target{n}"])
        wt = tensor(atlas[f"weight{n}"])
        wt = wt / wt.sum()

        def unit(v):
            w = v - (v * wt).sum((1, 2, 3), keepdim=True)
            return w / (((w * w * wt).sum((1, 2, 3), keepdim=True) + 1.0e-7) ** 0.5)

        target = unit(target)
        norm = tensor(2 / extent)

        def cost(x):
            c = tensor(x.reshape(size)).requires_grad_()
            u = field(B, c)
            moving = t.nn.functional.grid_sample(
                features,
                ((basegrid + u) * norm - 1)[None],
                align_corners=True,
                padding_mode="border",
            )[0]
            err = target - unit(moving)
            loss = ((t.sqrt(0.16 + err.square()) - 0.4) * wt).sum((1, 2, 3))
            value = loss[0] + 0.85 * loss[1]
            # Penalize total strain as well as variation in each correction.
            for axis, h in enumerate([max(1, step // 2), step * sp[1], step * sp[0]]):
                value = (
                    value
                    + 0.52 * (t.diff(prev + u, dim=axis) / h).square().mean()
                    + 0.00045 * t.diff(c, dim=axis).square().mean()
                )
            value = value + 0.00032 * c.square().mean()
            value.backward()
            return value.item(), c.grad.numpy().ravel().astype(float)

        opt = minimize(
            cost,
            np.zeros(np.prod(size)),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": steps, "ftol": 1e-7},
        )
        coeffs.append(tensor(opt.x.reshape(size)))

    # Dense orientation check and validation with original intensities on an independent sampling grid.
    ax = [np.arange(15, 185, 2), np.arange(2, 189, 2), np.arange(3, 69)]
    zz, yy, xx = np.meshgrid(*ax[::-1], indexing="ij")
    coords = np.stack([xx, yy, zz], -1)
    u = sum(field(basis(ax, c.shape), c).numpy() for c in coeffs)
    du = np.stack(np.gradient(u, 1.0, sp[1] * 2, sp[0] * 2, axis=(0, 1, 2))[::-1], -1)
    dv = sum(sample(orig, c) for c in coeffs)
    factor = 1.0
    while True:
        v = orig + dv * factor / sp
        det = np.linalg.det(np.eye(3) + factor * du)
        if (
            det.min() > 0.23
            and det.max() < 3.4
            and (v >= 0).all()
            and (v < np.array(im.shape[::-1]) - 1).all()
        ):
            break
        factor *= 0.94
        if factor < 0.2:
            raise ValueError("Unsafe deformation")
    sel = atlas["selection"]
    A = atlas["validation"]
    V = gaussian(im[crop], 0.6)

    def corr(k):
        return float(
            np.corrcoef(
                A, nd.map_coordinates(V, ((coords + k * u / sp)[sel].T[::-1]), order=1)
            )[0, 1]
        )

    stats = dict(
        correlation_before=corr(0),
        correlation_after=corr(factor),
        minimum_jacobian=float(det.min()),
        maximum_jacobian=float(det.max()),
        mean_vertex_displacement_um=float(np.linalg.norm(factor * dv, axis=1).mean()),
    )

    return (
        v,
        stats,
        dict(
            factor=factor,
            spacing=sp,
            offset=offset,
            extent=extent,
            **{f"c{i}": c.numpy() for i, c in enumerate(coeffs)},
        ),
    )
