import numpy as np
from scipy import ndimage as nd

from ..geometry import blur, sp


# Scanline mesh filling from HB_run.py
def fill(tri):
    lo = np.ceil(tri[:, :, :2].min(1)).astype(int)
    sz = np.floor(tri[:, :, :2].max(1)).astype(int) - lo + 1
    n = sz.prod(1)
    ix = np.repeat(np.arange(len(n)), n)
    j = np.arange(len(ix)) - np.repeat(n.cumsum() - n, n)
    xy = lo[ix] + np.column_stack([j % sz[ix, 0], j // sz[ix, 0]])
    a, b, c = tri[ix].transpose(1, 0, 2)
    b -= a
    c -= a
    d = xy - a[:, :2]
    det = b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        u = (d[:, 0] * c[:, 1] - d[:, 1] * c[:, 0]) / det
        w = (b[:, 0] * d[:, 1] - b[:, 1] * d[:, 0]) / det
    with np.errstate(invalid="ignore"):
        keep = (u >= 0) & (w >= 0) & (u + w <= 1)
    z = np.ceil(a[keep, 2] + u[keep] * b[keep, 2] + w[keep] * c[keep, 2]).astype(int)
    x, y = xy[keep].T
    q = np.array([x.min(), y.min(), z.min()])
    m = np.zeros((x.max() - q[0] + 1, y.max() - q[1] + 1, z.max() - q[2] + 1), np.uint8)
    np.bitwise_xor.at(m, (x - q[0], y - q[1], z - q[2]), 1)
    m = np.cumsum(m, axis=2) % 2
    assert not m[:, :, -1].any()
    return np.argwhere(m) + q


def component(m, seed):
    cc, n = nd.label(m)
    if n == 0:
        raise ValueError("empty glomerulus")
    # Move the seed to the nearest substantial connected candidate when
    # the original centroid falls in a gap or loses a voxel to its neighbor.
    counts = np.bincount(cc.ravel())
    counts[0] = 0
    if counts[cc[seed]] < 0.5 * counts.max():
        p = np.argwhere(counts[cc] >= 0.5 * counts.max())
        seed = tuple(p[np.argmin(np.linalg.norm((p - seed) * sp, axis=1))])
    k = cc[seed]
    return nd.binary_fill_holes(cc == k)


def posterior(im, mesh, table):
    # Work in physical Z,Y,X. In this JRC2018 stack +Z is posterior.
    rows = {r["name"]: r for r in table}

    def center(name):
        return np.array([float(rows[name][k]) for k in "zyx"]) * sp

    v, p = center("V"), center("VP5")
    gap = p[0] - v[0]
    assert gap > 0
    # Search near the ventral protrusion. Prefer a bright core with dark
    # surroundings and leave posterior space for VP5. No fixed slice offsets.
    ref = v + 0.77 * (p - v)
    ref[1] += 1.15
    lo = np.maximum(0, np.floor((ref - 16) / sp).astype(int))
    hi = np.minimum(im.shape, np.ceil((ref + 16) / sp).astype(int))
    crop = im[tuple(map(slice, lo, hi))]
    core = blur(crop, 2.2)
    outer = blur(crop, 5.0)
    xyz = (np.indices(crop.shape).T + lo) * sp
    norm = np.percentile(core, 97)
    quality = (core - 0.84 * outer).T / norm - 0.04 * (
        ((xyz - ref) / [3, 3, 3.5]) ** 2
    ).sum(-1)
    quality[
        (xyz[..., 0] < v[0] + 0.4 * gap)
        | (xyz[..., 0] > p[0])
        | (xyz[..., 1] < p[1] - 0.5)
    ] = -np.inf
    target = xyz[np.unravel_index(quality.argmax(), quality.shape)]
    shift = target - v

    faces = mesh["faces_id_abc"]
    points = mesh["xyz"].copy()
    # Local deformation. Compress along the posterior axis, with a dorsal
    # component for VP5 to follow the ventral edge. Smaller shifts decay
    # with physical distance to VP5 and are capped at the stack boundary.
    for name in ["V", "VP5", "VP1m", "VP2", "VP3"]:
        r = rows[name]
        i = int(r["id"])
        c = center(name)
        ix = np.unique(faces[faces[:, 0] == i, 1:])
        q = points[ix, ::-1] * sp - c
        if name == "V":
            delta = shift
            q *= [0.80, 0.90, 0.94]
        else:
            w = np.exp(-0.5 * np.sum(((c - p) / [7, 8, 8]) ** 2))
            delta = np.array([0.53 * shift[0], -0.26 * shift[0], 0.25 * shift[2]]) * w
            delta[0] = min(delta[0], max(0, 68 - c[0] - q[:, 0].max()))
            q[:, 0] *= 1 - 0.18 * w
            q[:, 1] *= 1 - 0.08 * w
        points[ix] = ((q + c + delta) / sp)[:, ::-1]
        for key, value in zip("zyx", (c + delta) / sp):
            r[key] = str(value)
    return dict(xyz=points, faces_id_abc=faces)


def segment(im, mesh, table, cache, affected):
    # Fitted surfaces define a signed distance prior. Resolve initial overlaps by depth.
    v = mesh["xyz"]
    f = mesh["faces_id_abc"]
    if cache:
        smooth, scale, contrast, signal = cache["images"]
    else:
        smooth = blur(im, 0.65)
        local = blur(smooth, 3.2)
        scale = np.maximum(
            np.sqrt(np.maximum(0, blur(smooth**2, 3.2) - local**2)),
            np.percentile(smooth, 98) * 0.055,
        )
        contrast = np.clip((smooth - local) / scale, -2, 2)
        signal = np.clip(smooth / np.percentile(smooth, 99), 0, 1.5)
        cache["images"] = smooth, scale, contrast, signal
    labels = np.zeros(im.shape, "u1")
    best = np.full(im.shape, -100, "f")
    regions = []
    for row in table:
        i = int(row["id"])
        if i in cache:
            regions.append(cache[i][0])
            continue
        pts = fill(v[f[f[:, 0] == i, 1:]])[:, ::-1]
        lo = np.maximum(0, pts.min(0) - [6, 12, 12])
        hi = np.minimum(im.shape, pts.max(0) + [7, 13, 13])
        sl = tuple(map(slice, lo, hi))
        mask = np.zeros(hi - lo, bool)
        mask[tuple((pts - lo).T)] = 1
        d = blur(
            nd.distance_transform_edt(mask, sp) - nd.distance_transform_edt(~mask, sp),
            0.54,
        )
        center = np.array([float(row[k]) for k in "zyx"]) - lo
        radius = np.linalg.norm((np.indices(mask.shape).T - center) * sp, axis=-1).T
        # Start near the fitted centroid, favoring a bright, deep interior voxel.
        seed = tuple(
            np.unravel_index(
                np.argmax(
                    np.where(
                        mask, 0.6 * contrast[sl] + 0.35 * d - 0.22 * radius**2, -1e5
                    )
                ),
                mask.shape,
            )
        )
        win = mask & (d > best[sl])
        labels[sl][win] = i
        best[sl][win] = d[win]
        regions.append((i, sl, d, seed, mask.sum()))
    before = labels.copy()
    # Search along the outward normal of the fitted surface. The inner
    # intensity is a contrast reference, discouraging cuts through bright cores.
    best.fill(0)
    labels.fill(0)
    for i, sl, d, seed, n in regions:
        if i in cache:
            score = cache[i][1]
            win = score > best[sl]
            labels[sl][win] = i
            best[sl][win] = score[win]
            continue
        band = np.abs(d) < 4.6
        q = np.array(np.nonzero(band))
        normal = -np.array(np.gradient(d, *sp))[:, band]
        normal /= np.maximum(0.2, np.linalg.norm(normal, axis=0))
        direction = normal / sp[:, None]
        foot = q + direction * d[band]
        offsets = np.arange(-4, 5.1, 0.5)
        coords = foot[:, :, None] + direction[:, :, None] * offsets
        values = nd.map_coordinates(smooth[sl], coords, order=1, mode="nearest")
        den = nd.map_coordinates(scale[sl], foot, order=1, mode="nearest")[:, None]
        # Displacement in microns. Sample just inside each proposed cut.
        delta = offsets[3:] + 0.4
        cost = (values[:, 3:] - 0.44 * values[:, :-3]) / den + 0.085 * delta**2
        move = np.zeros_like(d)
        move[band] = delta[cost.argmin(1)]
        field = blur(move, 1.35) / np.maximum(0.1, blur(band, 1.35))
        adjusted = d + field
        # Keep volume near the prior and favor the seed neighborhood.
        adjusted += np.clip(
            np.partition(adjusted.ravel(), -n)[-n] * (-0.45), -0.85, 0.85
        )
        # Penalize extension into dim background even if the boundary there is dark.
        score = blur(adjusted, 0.64) - 1.45 * np.clip(0.51 - signal[sl], 0, 0.55)
        score += 0.85 * np.exp(
            -np.sum(((np.indices(d.shape).T - seed) * sp) ** 2, axis=-1).T / 6
        )

        # Preserve the deepest part of small, low-signal priors when the cut would collapse.
        if np.count_nonzero(score > 0) < 0.65 * n:
            score = np.maximum(
                score, d - np.partition(d.ravel(), -int(0.6 * n))[-int(0.6 * n)] + 0.05
            )
        if i not in affected:
            cache[i] = ((i, sl, d, seed, n), score)
        win = score > best[sl]
        labels[sl][win] = i
        best[sl][win] = score[win]
    for i, sl, d, seed, n in regions:
        a = labels[sl]
        m = a == i
        keep = component(m, seed)
        a[m & ~keep] = 0
        a[keep & (a == 0)] = i
        assert keep.any()
    return before, labels, regions


def initial(im, mesh, table, correct=True):
    affected = [
        int(r["id"]) for r in table if r["name"] in ("V", "VP5", "VP1m", "VP2", "VP3")
    ]
    cache = {}
    _, old, _ = segment(im, mesh, table, cache, affected)
    if not correct:
        return old
    mesh = posterior(im, mesh, table)
    before, labels, regions = segment(im, mesh, table, cache, affected)
    cache.clear()
    fixed = (old > 0) & ~np.isin(old, affected)
    labels[~np.isin(labels, affected)] = 0
    labels[fixed] = old[fixed]
    for i, sl, d, seed, n in regions:
        if i in affected:
            m = labels[sl] == i
            labels[sl][m & ~component(m, seed)] = 0
            assert (labels[sl] == i).any()
    return labels
