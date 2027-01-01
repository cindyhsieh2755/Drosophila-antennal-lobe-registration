import numpy as np
from scipy import ndimage as nd

from ..geometry import blur, quality, sp


def local_fit(m, im, smooth, noise, idx):
    # Estimate displacement from v02 inner boundary voxel centers in microns.
    # Correct the signed distance zero crossing for anisotropic voxel spacing.
    d = blur(nd.distance_transform_edt(m, sp) - nd.distance_transform_edt(~m, sp), 0.48)
    shell = m & ~nd.binary_erosion(m)
    p = np.array(np.nonzero(shell))
    normals = -np.asarray(np.gradient(d, *sp))[:, shell]
    normals /= np.maximum(0.01, np.linalg.norm(normals, axis=0))
    r = np.arange(-4.4, 3.21, 0.4)
    samples = p[:, :, None] + normals[:, :, None] * r / sp[:, None, None]
    val = nd.map_coordinates(smooth, samples, order=1, mode="nearest")
    # Discourage boundaries in empty tissue. Reward sustained interior
    # brightness relative to the cut. First three samples supply the interior.
    inside = val[:, :-3]
    for k in range(1, 4):
        inside = inside + val[:, k : len(r) - 3 + k]
    inside = (inside - val[:, 3:]) / 3
    radii = r[3:]
    den = noise[shell][:, None]
    cost = (val[:, 3:] - 0.76 * inside) / den + 0.051 * radii**2
    choice = np.argmin(cost, axis=1)
    move = radii[choice]
    wt = np.clip((cost[:, 8] - cost.min(1)) + 0.22, 0.22, 1.4)
    center = np.asarray(nd.center_of_mass(m))
    xyz = (p.T - center) * sp
    # Normal component of translation + infinitesimal rotation + axis scaling.
    mat = np.column_stack((normals.T, np.cross(xyz, normals.T), xyz * normals.T))
    limits = np.array([1.2] * 3 + [0.21] * 3 + [0.145] * 3)
    if idx in (25, 58):
        limits[:3] = 0.75
    reg = np.diag(0.018 * len(move) / limits**2)
    param = np.linalg.solve((mat.T * wt) @ mat + reg, (mat.T * wt) @ move)
    param = np.clip(param, -limits, limits)
    for part, cap in [(param[:3], limits[0]), (param[3:6], 0.21)]:
        part *= min(1, cap / max(1e-9, np.linalg.norm(part)))
    pred = mat @ param
    # Smooth the remaining local residuals along the surface, preserving
    # broad axes and avoiding voxel-by-voxel fits to noise.
    a = np.zeros_like(d)
    b = np.zeros_like(d)
    a[shell] = pred + 0.74 * np.clip(move - pred, -1.65, 1.65)
    b[shell] = 1
    field = blur(a, 1.18) / np.maximum(0.012, blur(b, 1.18))
    field -= 0.53 * np.mean(field[shell])
    field = np.clip(field, -2.15, 2.15)
    # Select a step on the original, unsmoothed intensities.
    b0, c0, k0 = quality(m, im)
    n = m.sum()
    best = None
    gain = -np.inf
    for step in (1.0, 0.55, 1.3, 0.8):
        score = d + step * field
        trial = score > 0
        volume = trial.sum() / n
        if volume < 0.78 or volume > 1.24:
            continue
        edge, core, k = quality(trial, im)
        if not np.isfinite(k):
            continue
        objective = ((b0 - edge) * 0.65 + k - (k0 if np.isfinite(k0) else 0)) / np.mean(
            den
        ) - 1.8 * (volume - 1) ** 2
        if objective > gain:
            gain = objective
            best = (score, step)
    if best is None:
        return d, 0.0, param
    return best[0], best[1], param


def segment(im, old):
    smooth = blur(im, 0.5)
    local = blur(smooth, 2.5)
    noise = np.maximum(
        np.sqrt(np.maximum(0, blur(smooth**2, 2.5) - local**2)),
        np.percentile(smooth[::2], 98) * 0.055,
    )
    regions = {}
    scores = np.zeros_like(im, dtype="f")
    labels = np.zeros_like(old)
    for i, bbox in enumerate(nd.find_objects(old), 1):
        sl = tuple(
            slice(max(0, x.start - pad), min(l, x.stop + pad))
            for x, pad, l in zip(bbox, (4, 7, 7), old.shape)
        )
        m = old[sl] == i
        score, step, param = local_fit(m, im[sl], smooth[sl], noise[sl], i)
        regions[i] = (sl, m, quality(m, im[sl]), step, param)
        win = score > scores[sl]
        labels[sl][win] = i
        scores[sl][win] = score[win]
    # Resolve competition, then require better measured contrast and darker
    # boundaries. Recheck neighbors after restoring any rejected label.
    locked = set()
    while True:
        rejected = []
        for i, (sl, m, (b0, c0, k0), step, param) in regions.items():
            if i in locked:
                continue
            block = labels[sl]
            trial = block == i
            cc, num = nd.label(trial)
            if num > 1:
                keep = 1 + np.argmax(np.bincount(cc[m], minlength=num + 1)[1:])
                block[trial & (cc != keep)] = 0
                trial = block == i
            n = trial.sum()
            ratio = n / m.sum()
            if (
                not 0.76 <= ratio <= 1.25
                or 2 * (m & trial).sum() / (n + m.sum()) < 0.78
            ):
                rejected.append(i)
                continue
            shift = np.linalg.norm(
                (np.array(nd.center_of_mass(trial)) - nd.center_of_mass(m)) * sp
            )
            edge, core, k = quality(trial, im[sl])
            if (
                shift > (0.85 if i in (25, 58) else 1.5)
                or not np.isfinite(k)
                or edge > b0
                or (np.isfinite(k0) and k < k0)
            ):
                rejected.append(i)
        if not rejected:
            break
        for i in rejected:
            sl, m, *_ = regions[i]
            a = labels[sl]
            a[a == i] = 0
            a[m] = i
        locked.update(rejected)
    return labels, regions, locked
