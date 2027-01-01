import numpy as np
from scipy import ndimage as nd

from ..geometry import blur, sp
from . import split_merge as v


def unit(p):
    return p / max(1.0e-8, np.linalg.norm(p))


def graph(a, im):
    w = blur(im, 0.65)
    w /= np.median(w[a > 0])
    stats = {}
    links = {}
    for i, bb in enumerate(nd.find_objects(a), 1):
        sl = v.expand(bb, a.shape, [3, 6, 6])
        m = a[sl] == i
        er = nd.binary_erosion(m)
        core = w[sl][er].mean() if er.any() else w[sl][m].mean()
        axis = np.sqrt(np.linalg.eigvalsh(np.cov((np.argwhere(m) * sp).T)))
        stats[i] = dict(
            core=float(core),
            contrast=float(core - w[sl][m & ~er].mean()),
            elongation=float(axis[-1] / max(0.01, axis[0])),
            voxels=int(m.sum()),
            tier=1,
        )
        shell = nd.binary_dilation(m) & ~m
        for j in np.unique(a[sl][shell]):
            if not j:
                continue
            face = shell & (a[sl] == j)
            p = np.argwhere(face) + [x.start for x in sl]
            sides = w[sl][face]
            links[i, int(j)] = dict(
                count=len(p),
                slices=len(np.unique(p[:, 0])),
                point=p.mean(0) * sp,
                intensity=float(sides.mean()),
                persistent=float(np.mean(sides >= core)),
            )
    # Assess each interface in both directions even with zero free tissue.
    for (i, j), l in links.items():
        cut = (l["intensity"] + links[j, i]["intensity"]) / 2
        l["ratio"] = cut / stats[i]["core"]
        l["weakness"] = np.clip((0.11 - stats[i]["contrast"]) / 0.10, 0, 1)
        persistence = (
            min(1, l["slices"] / 8) * min(1, l["count"] / 100) * l["persistent"]
        )
        l["risk"] = (
            persistence
            * max(0, l["ratio"] - 1)
            * (0.5 + l["weakness"])
            * np.clip(stats[i]["elongation"] / 2, 0.8, 1.5)
        )
    return stats, links, w


def neighborhoods(a, st, links):
    c = v.centers(a) * sp
    candidates = []
    for (i, j), link in links.items():
        if link["risk"] < 0.24:
            continue
        direction = unit(c[j] - c[i])
        # Continue through a second bright interface in roughly the same direction.
        # A terminal neighbor may donate tissue without losing its entire identity.
        tails = []
        for (u, k), edge in links.items():
            if u != j or k == i or edge["count"] < 40:
                continue
            forward = unit(edge["point"] - c[j]) @ direction
            ratio = edge["intensity"] / min(st[j]["core"], st[k]["core"])
            if forward <= 0 or ratio < 0.95:
                continue
            tails.append((forward * ratio * min(1, edge["count"] / 150), k))
        group = [i, j]
        if tails:
            group.append(max(tails)[1])
        candidates.append((link["risk"], group))
    return sorted(candidates, reverse=True)


def redistribute(a, im):
    """Enumerate directed chain partitions using the split-and-merge labels and raw intensities."""
    st, edges, w = graph(a, im)
    center = v.centers(a) * sp
    groups = neighborhoods(a, st, edges)
    out = a.copy()
    log = []
    busy = set()
    for risk, g in groups:
        i, j = g[:2]

        def logrow(kind, reason, gain=0, accepted=False):
            log.append(
                dict(
                    group=" ".join(map(str, g)),
                    risk=float(risk),
                    proposal=kind,
                    decision=reason,
                    gain=float(gain),
                    accepted=int(accepted),
                )
            )

        if busy.intersection(g):
            logrow("keep", "overlap with accepted group")
            continue
        edge = edges[i, j]
        radii = {u: v.radius(st[u]["voxels"]) for u in g}
        if edge["count"] < 0.025 * min(st[i]["voxels"], st[j]["voxels"]):
            logrow("keep", "small peripheral contact")
            continue
        if min(edge["intensity"], edges[j, i]["intensity"]) < 1:
            logrow("keep", "interface below AL median")
            continue
        if np.linalg.norm(center[i] - center[j]) > 1.3 * (radii[i] + radii[j]):
            logrow("keep", "contact only at distant extremities")
            continue
        st[i]["tier"] = st[j]["tier"] = 3
        if len(g) > 2:
            st[g[2]]["tier"] = 2
        pts = np.argwhere(np.isin(a, g))
        low = np.maximum(0, pts.min(0) - [4, 8, 8])
        high = np.minimum(a.shape, pts.max(0) + [5, 9, 9])
        sl = tuple(map(slice, low, high))
        old = out[sl]
        signal = w[sl]
        grid = (np.moveaxis(np.indices(old.shape, dtype="f"), 0, -1) + low) * sp
        masks = [old == u for u in g]
        region = np.isin(old, g)
        allow = region | ((old == 0) & (nd.distance_transform_edt(~region, sp) < 1.3))

        def distance(p):
            return v.dist(grid, p)

        def stats(m):
            p = grid[m]
            er = nd.binary_erosion(m)
            if not er.any():
                return None
            inner = signal[er].mean()
            rim = signal[m & ~er].mean()
            return (
                p.mean(0),
                float(inner),
                float(inner - rim),
                float(len(p)),
                float(
                    np.mean(np.sum((p - p.mean(0)) ** 2, 1)) ** 0.5 / v.radius(len(p))
                ),
            )

        baseline = [stats(m) for m in masks]
        if any(t is None for t in baseline):
            logrow("keep", "no measurable core")
            continue

        def seam_cost(parts, data):
            # Bright continuous interfaces through a weak core are suspect.
            # Scale by physical contact support. Coverage below discourages
            # leaving unassigned bright tissue between the cores.
            total = 0.0
            for h in range(1, len(parts)):
                a1, a2 = parts[h - 1 : h + 1]
                contact = (nd.binary_dilation(a1) & a2) | (nd.binary_dilation(a2) & a1)
                if not contact.any():
                    continue
                weak_core = min(data[h - 1][1], data[h][1])
                excess = max(0.0, signal[contact].mean() / weak_core - 1.0)
                fraction = contact.sum() / min(data[h - 1][3], data[h][3])
                total += excess * min(1.0, fraction / 0.07)
            return total

        original_cut = seam_cost(masks, baseline)

        def score(parts):
            val = 0
            offsets = []
            data = []
            for h, (m, b) in enumerate(zip(parts, baseline)):
                if not 0.20 * b[3] <= m.sum() <= 1.65 * b[3]:
                    return -np.inf
                x = stats(m)
                if x is None:
                    return -np.inf
                shift = x[0] - b[0]
                if np.linalg.norm(shift) > (13 if h < 2 else 4):
                    return -np.inf
                if x[2] < min(0.015, b[2] - 0.025):
                    return -np.inf
                data.append(x)
                offsets.append(shift)
                val += (
                    (x[2] - b[2])
                    + 0.21 * (x[1] - b[1])
                    - 0.03 * np.log(x[3] / b[3]) ** 2
                )
                val -= 0.055 * (x[4] - b[4]) + 0.00055 * np.dot(shift, shift)
            # Reward coherent displacements while preserving the orientation of each pair.
            for h in range(1, len(parts)):
                prior = baseline[h][0] - baseline[h - 1][0]
                delta = offsets[h] - offsets[h - 1]
                angle = unit(prior) @ unit(prior + delta)
                if angle < 0:
                    val -= 0.15 * abs(angle)
                val -= 0.05 * (1 - angle) + 0.00065 * np.dot(delta, delta)
            val += 0.55 * (original_cut - seam_cost(parts, data))
            new = np.logical_or.reduce(parts)
            val += (
                0.55
                * np.sum(
                    (new.astype(float) - region) * np.clip(signal - 0.90, -0.45, 0.45)
                )
                / region.sum()
            )
            return val

        options = [(0.0, "keep", masks)]

        def add(kind, parts):
            clean = [v.component(m) for m in parts]
            gain = score(clean)
            if np.isfinite(gain):
                options.append((gain, kind, clean))

        # Alternative 1: shrink unsupported margins, leaving identities in place.
        add("trim", [m & ((signal > 0.8) | (v.signed(m) > 1.4)) for m in masks])
        # Alternative 2: swap identity ownership directly.
        add("exchange", [masks[1], masks[0]] + masks[2:])
        # Alternative 3: combine the first two labels and recover two cores,
        # allowing a bounded incursion across the terminal label's interface.
        face = (edge["point"] + edges[j, i]["point"]) / 2
        direction = unit(center[j] - center[i])
        pooled = masks[0] | masks[1]
        weighted = np.maximum(signal - np.median(signal[pooled]), 0) ** 2 * pooled
        weighted *= np.exp(-0.5 * (distance(face) / radii[i]) ** 2)
        if weighted.sum() == 0:
            weighted = pooled.astype(float)
        core = (grid * weighted[..., None]).sum((0, 1, 2)) / weighted.sum()
        start = 0.55 * core + 0.30 * face + 0.15 * center[j]
        extension = center[j] + direction * radii[j]
        if len(g) > 2:
            k = g[2]
            border = (edges[j, k]["point"] + edges[k, j]["point"]) / 2
            extension = 0.58 * extension + 0.42 * (border + 0.42 * radii[j] * direction)
            tail = v.signed(masks[2])
        else:
            tail = np.full(old.shape, -5.0)
        # Fit both labels on the same voxel grid. Vary shape, radius and
        # displacement. Keep the terminal core and locked surroundings intact.
        for movement in (0.65, 1.0, 1.22):
            p1 = center[i] + movement * (start - center[i])
            for advance in (0.75, 1.0, 1.2):
                p2 = center[j] + advance * (extension - center[j])
                for fraction, relative in [
                    (0.62, 1.0),
                    (0.74, 0.8),
                    (0.74, 1.0),
                    (0.84, 0.76),
                    (0.84, 1.0),
                    (0.90, 1.0),
                ]:
                    fields = []
                    for u, p in [(i, p1), (j, p2)]:
                        r = radii[u] * fraction * (relative if u == j else 1.0)
                        d = distance(p)
                        local = (
                            np.percentile(signal[allow & (d < r)], 60)
                            if (allow & (d < r)).any()
                            else 1.0
                        )
                        threshold = max(0.85, local - 0.18)
                        field = r - d + np.clip((signal - threshold) * 5, -1.9, 1.15)
                        field -= np.maximum(tail - 1.25, 0)
                        fields.append(blur(field, 0.48))
                    first = allow & (fields[0] > 0) & (fields[0] >= fields[1])
                    second = allow & (fields[1] > 0) & (fields[1] > fields[0])
                    parts = [first, second]
                    if len(g) > 2:
                        last = masks[2] & ~(first | second)
                        last &= (signal > 0.83) | (tail > 1.2)
                        parts.append(last)
                    add("redistribute", parts)
        gain, kind, parts = max(options, key=lambda t: t[0])
        for op in ["trim", "exchange", "redistribute"]:
            candidates = [val for val, tag, _ in options if tag == op]
            if not candidates:
                logrow(op, "failed safeguards")
            else:
                ok = op == kind and gain > 0.045
                logrow(
                    op,
                    "accepted" if ok else "kept higher scoring alternative",
                    max(candidates),
                    ok,
                )
        if gain <= 0.045:
            continue
        out[sl][region] = 0
        for u, m in zip(g, parts):
            assert not out[sl][m].any()
            out[sl][m] = u
        busy.update(g)
    return out, st, edges, log
