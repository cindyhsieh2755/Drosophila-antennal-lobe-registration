import numpy as np
from scipy import ndimage as nd

from ..geometry import blur, quality, sp


def expand(sl, shape, pad):
    return tuple(
        slice(max(0, x.start - k), min(n, x.stop + k))
        for x, n, k in zip(sl, shape, pad)
    )


def component(m):
    lab, n = nd.label(m)
    if n < 2:
        return m
    return lab == np.bincount(lab.ravel())[1:].argmax() + 1


def signed(m):
    return blur(
        nd.distance_transform_edt(m, sp) - nd.distance_transform_edt(~m, sp), 0.52
    )


def radius(n):
    return np.cbrt(n * sp.prod() * 3 / (4 * np.pi))


def dist(grid, c):
    return np.sqrt(np.sum((grid - c) ** 2, axis=-1))


def centers(a):
    return np.vstack(
        [np.zeros(3), nd.center_of_mass(a > 0, a, np.arange(1, int(a.max()) + 1))]
    )


def diagnose(a, im, reference_scale=None):
    ids = np.arange(1, int(a.max()) + 1)
    n = np.bincount(a.ravel())
    c = centers(a) * sp
    v = blur(im, 0.65)
    scale = reference_scale if reference_scale is not None else np.median(v[a > 0])
    v /= scale
    bright = blur(v, 1.1)
    envelope = blur(a > 0, 5.0)
    stats = {}
    edges = {}
    for i, bb in enumerate(nd.find_objects(a), 1):
        sl = expand(bb, a.shape, [3, 6, 6])
        b = a[sl]
        w = v[sl]
        m = b == i
        q = np.argwhere(m) * sp
        axes = np.sqrt(np.linalg.eigvalsh(np.cov(q.T)))
        core = nd.binary_erosion(m)
        interior = w[core].mean() if core.any() else w[m].mean()
        shell = nd.binary_dilation(m) & (b > 0) & ~m
        stats[i] = dict(
            core=interior,
            contrast=interior - w[m & ~core].mean(),
            dim=np.mean(w[m] < 0.75),
            elongation=axes[-1] / axes[0],
            spread=axes[-1] / radius(n[i]),
            surface=1 - envelope[sl][m].mean(),
        )
        edges[i] = {}
        for j, count in enumerate(np.bincount(b[shell])):
            if count < max(20, 0.04 * shell.sum()):
                continue
            q = shell & (b == j)
            pos = (np.array(nd.center_of_mass(q)) + [x.start for x in sl]) * sp
            edges[i][j] = (count, w[q].mean(), pos)
    # An exposed, extremely dim label is a candidate for reallocation
    # by splitting a nearby oversized or elongated structure.
    weak = [i for i in ids if stats[i]["dim"] > 0.85 and stats[i]["contrast"] < 0.06]
    # Find persistent thick unlabelled tissue. Require support from surrounding AL.
    free = blur(nd.distance_transform_edt((a == 0) & (v > 0.91), sp), 0.6)
    peaks = np.argwhere(
        (free == nd.maximum_filter(free, (5, 9, 9))) & (free > 1.45) & (envelope > 0.18)
    )
    events = []
    for q in peaks:
        p = tuple(q)
        if free[p] < 1.9 or v[p] < 1.1:
            continue
        sl = tuple(slice(max(0, x - k), x + k) for x, k in zip(q, [6, 12, 12]))
        support = np.bincount(a[sl].ravel(), minlength=len(n))
        for i in ids:
            if support[i] < 50 or i in weak:
                continue
            delta = q * sp - c[i]
            d = np.linalg.norm(delta)
            if d > 18 or d < 1:
                continue
            partners = []
            for j, (count, cut, pos) in edges[i].items():
                # A bright seam opposite the uncovered tissue suggests that
                # this label is cutting through its neighbor.
                align = (
                    -(pos - c[i]) @ delta / max(0.01, np.linalg.norm(pos - c[i]) * d)
                )
                ratio = cut / min(stats[i]["core"], stats[j]["core"])
                if count < 65 or ratio < 0.98 or align < 0.05:
                    continue
                merit = (
                    min(1, count / 200)
                    * (0.5 + 0.5 * align)
                    * min(1.6, 1 + 3 * (ratio - 1))
                )
                partners.append((merit, j))
            if not partners:
                continue
            partners.sort(reverse=True)
            merit = partners[0][0] + 0.25 * sum(t[0] for t in partners[1:])
            conf = (
                merit
                + 0.35 * min(1, support[i] / 600)
                + 0.22 * (free[p] - 2)
                + 0.6 * (v[p] - 1)
                - 0.025 * d
                + 0.9 * (stats[i]["core"] - 1)
            )
            events.append((float(conf), i, q, [j for t, j in partners if t > 0.23]))
    events.sort(key=lambda x: -x[0])
    return stats, weak, events, c, n, v, bright, scale


def propose(a, im, reference_scale=None):
    st, weak, events, c, n, v, bright, scale = diagnose(a, im, reference_scale)
    out = a.copy()
    used = set()
    log = []

    def local(group, p):
        points = np.vstack((np.argwhere(np.isin(a, group)), p))
        low = np.maximum(0, points.min(0) - [8, 16, 16])
        high = np.minimum(a.shape, points.max(0) + [9, 17, 17])
        sl = tuple(map(slice, low, high))
        grid = (
            np.moveaxis(np.indices(a[sl].shape, dtype="f"), 0, -1) * sp.astype("f")
            + low * sp
        )
        return sl, grid

    def merit(before, after, group, sl):
        # Compare each proposal with the current labels. Log-volume and distance
        # discourage destroying a label to gain a small fluorescence improvement.
        w = v[sl]
        raw = im[sl]
        vals = []
        for j in group:
            m = after == j
            count = m.sum()
            if count < 0.18 * n[j] or count > 1.95 * n[j] or nd.label(m)[1] != 1:
                return -np.inf
            old = before == j
            shift = np.linalg.norm(
                (np.array(nd.center_of_mass(m)) - nd.center_of_mass(old)) * sp
            )
            if shift > 19 or (shift > 4 and j != group[0]):
                return -np.inf
            edge, core, k = quality(m, raw)
            b, h, k0 = quality(old, raw)
            if not np.isfinite(k) or k <= 0:
                return -np.inf
            vals.append(
                (k - k0 + 0.3 * (core - h)) / scale
                - 0.022 * np.log(count / n[j]) ** 2
                - 0.001 * shift
            )
        gained = (after > 0) & (before == 0)
        lost = (before > 0) & (after == 0)
        tissue = np.clip(w - 0.87, -0.5, 0.5)
        coverage = (tissue[gained].sum() - tissue[lost].sum()) / n[group[0]]
        return np.mean(vals) + 0.42 * coverage

    def boundary_only(old, group, sl):
        # Conservative alternate hypothesis. Trim weak peripheral tissue
        # without changing label ownership across shared interfaces.
        trial = old.copy()
        for j in group:
            m = old == j
            weak_edge = (v[sl] < 0.74) & (blur(m, 1.2) < 0.82)
            retained = component(m & ~weak_edge)
            if retained.sum() > 0.82 * m.sum():
                trial[m & ~retained] = 0
        return merit(old, trial, group, sl), trial

    def record(kind, i, group, score, ok):
        log.append(
            dict(
                operation=kind,
                id=i,
                group=" ".join(map(str, group)),
                gain=round(float(score), 6),
                accepted=int(ok),
            )
        )

    seen = []
    for conf, i, q, partners in events:
        if (
            conf < 1.08
            or not partners
            or i in used
            or any(np.linalg.norm((q - r) * sp) < 5 for r in seen)
        ):
            continue
        group = [i] + [j for j in partners if j not in used and j not in weak][:3]
        if len(group) < 2:
            continue
        sl, grid = local(group, q)
        old = out[sl]
        w = v[sl]
        free = (old == 0) | (old == i)
        width = blur(nd.distance_transform_edt(free & (w > 0.91), sp), 0.65)
        # Let the center move into the bright gap, staying in its local basin.
        d = dist(grid, q * sp)
        support = width + 0.9 * (bright[sl] - 1) - 0.08 * d * d
        peak = grid[
            np.unravel_index(np.argmax(np.where(free, support, -np.inf)), w.shape)
        ]
        r = radius(n[i])
        distance = dist(grid, peak)
        # Expand neighbors through the former shared interface based on
        # their own centers, fluorescence support, and prior surface depth.
        base = old.copy()
        base[old == i] = 0
        best = np.zeros(w.shape, "f")
        for j in group[1:]:
            depth = signed(old == j)
            rad = radius(n[j])
            adj = blur((old == i) & (w > 0.90), 2.1)
            weight = (
                (adj + 0.15)
                * np.exp(-0.85 * (dist(grid, c[j]) / rad) ** 2)
                * np.clip(bright[sl] - 0.82, 0, 0.5)
            )
            if weight.sum() == 0:
                continue
            pull = grid[0, 0, 0] + np.array(nd.center_of_mass(weight)) * sp - c[j]
            anchor = c[j] + pull * min(2.0, 3.0 / max(0.01, np.linalg.norm(pull)))
            field = (
                1.2 * rad
                - dist(grid, anchor)
                + 0.4 * np.clip(depth, -3, 1)
                + np.clip((w - 0.91) * 5, -2, 1.7)
            )
            field += 0.8 * (old == i)
            field = blur(field, 0.45)
            take = free & (field > best)
            base[take] = j
            best[take] = field[take]
        h1, trimmed = boundary_only(old, group, sl)
        candidates = []
        for size in [0.77, 0.92, 1.05]:
            for cut in [0.9, 1.0]:
                field = blur(
                    size * r - distance + np.clip((w - cut) * 6, -2, 1.2), 0.42
                )
                m = component(free & (field > 0))
                trial = base.copy()
                trial[m] = i
                for j in group[1:]:
                    mask = trial == j
                    trial[mask & ~component(mask)] = 0
                    # Trim dim extensions facing background, keeping the inner core.
                    low = mask & (w < 0.74) & (blur(mask, 1.2) < 0.82)
                    kept = component((trial == j) & ~low)
                    if kept.sum() > 0.75 * n[j]:
                        trial[(trial == j) & ~kept] = 0
                gain = merit(old, trial, group, sl)
                candidates.append((gain, trial))
        gain, trial = max(candidates, key=lambda t: t[0])
        ok = gain > 0.012 and gain > h1
        record("merge_and_reseed", i, group, gain, ok)
        record("trim", i, group, h1, not ok and h1 > 0.012)
        if not ok and h1 > 0.012:
            out[sl] = trimmed
            used.update(group)
        if ok:
            out[sl] = trial
            used.update(group)
            seen.append(q)
    # A label unsupported by its image can be recovered by splitting
    # an elongated donor within the same neighborhood.
    for i in weak:
        candidates = []
        for j in st:
            if j == i or j in used or j in weak:
                continue
            arm = c[i] - c[j]
            length = np.linalg.norm(arm)
            if (
                length > 20
                or n[j] < 2 * n[i]
                or st[j]["spread"] < 0.58
                or st[j]["contrast"] > 0.14
            ):
                continue
            group = [i, j]
            sl, grid = local(group, np.rint(c[i] / sp).astype(int))
            old = out[sl]
            source = old == j
            w = v[sl]
            depth = signed(source)
            normal = -np.array(np.gradient(blur(old > 0, 6.0), *sp))[:, source].mean(1)
            normal /= max(0.00001, np.linalg.norm(normal))
            direction = arm / length + 1.25 * normal
            direction /= np.linalg.norm(direction)
            projection = (grid - c[j]) @ direction
            domain = source | ((old == 0) & (depth > -1.25))
            keep = component(source & ((w > 0.74) | (depth > 1.6)))
            for offset in np.arange(1, 3.6, 0.5):
                for cut in [0.75, 0.84, 0.91]:
                    field = blur(
                        np.minimum(
                            np.minimum(projection - offset, depth + 0.65), 5 * (w - cut)
                        ),
                        0.52,
                    )
                    piece = component(domain & (field > 0))
                    ratio = piece.sum() / n[i]
                    if not 0.38 < ratio < 1.7:
                        continue
                    rem = component(keep & ~piece)
                    if rem.sum() < 0.42 * n[j]:
                        continue
                    trial = old.copy()
                    trial[(old == i) | source] = 0
                    trial[rem] = j
                    trial[piece] = i
                    gain = merit(old, trial, group, sl) - 0.04 * (ratio - 1) ** 2
                    candidates.append((gain, sl, trial, group))
        if candidates:
            gain, sl, trial, group = max(candidates, key=lambda t: t[0])
            record("split", i, group, gain, gain > 0.012)
            if gain > 0.012:
                out[sl] = trial
                used.update(group)
    # Dynamic tiers. Only approved local groups can modify the image.
    for i in st:
        st[i]["tier"] = (
            3
            if i in weak or any(t >= 1.08 and j == i for t, j, q, g in events)
            else 2
            if any(t >= 1.08 and i in g for t, j, q, g in events) or i in used
            else 1
        )
    return out, log, st, events, weak
