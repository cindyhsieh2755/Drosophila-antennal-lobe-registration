"""Single-lobe pipeline with transactional output."""

import tempfile
from pathlib import Path

import numpy as np
import tifffile as tf

from . import atlas, export
from .preprocessing import map_grid, read, restore, validate
from .segmentation import initial, redistribution, refinement, split_merge


def fit(im, posterior):
    import torch

    from .registration import register

    data = atlas.load()
    threads = torch.get_num_threads()
    try:
        torch.set_num_threads(1)
        v, stats, warp = register(im, data)
    finally:
        torch.set_num_threads(threads)
    if not np.isfinite(list(stats.values())).all():
        raise ValueError("Unstable registration. Check fluorescence and alignment.")
    faces = data["faces_id_abc"]
    raw = initial.initial(
        im,
        dict(xyz=v, faces_id_abc=faces),
        atlas.fitted_table(v, faces),
        correct=posterior,
    )
    return refinement.segment(im, raw)[0], stats, warp


def segment(
    input,
    output,
    *,
    labels=None,
    side="right",
    mode="aligned",
    channel=None,
    voxel_size=None,
    iterations=3,
    posterior=True,
    save_warp=False,
    fiji=None,
    min_correlation=0.7,
):
    """Segment one stack. The output directory must be new."""
    input, out = Path(input), Path(output)
    if out.exists():
        raise FileExistsError(f"Choose a new output folder. Already exists: {out}")
    if (
        side not in ("left", "right")
        or mode not in ("aligned", "cropped")
        or not 1 <= iterations <= 8
        or not -1 <= min_correlation <= 1
    ):
        raise ValueError("Invalid pipeline options")
    meta = atlas.verify()
    image, spacing = read(input, channel, voxel_size, mode)
    im = map_grid(image, side, mode)
    if np.percentile(im[:, :, 185:385], 95) <= 0:
        raise ValueError("Insufficient fluorescence in target field")

    def native(a):
        return restore(a, image.shape, side, mode)

    report = dict(
        input=input.name,
        atlas=meta["version"],
        side=side,
        mode=mode,
        channel=channel,
        spacing_xyz_um=spacing[::-1].tolist(),
        shape_zyx=list(image.shape),
        review=[],
        min_correlation=min_correlation,
        iteration_limit=iterations,
        changed_voxels_split_merge=[],
    )
    warp = None
    if labels is None:
        a, stats, warp = fit(im, posterior)
        report.update(registration=stats, posterior=posterior)
        if stats["correlation_after"] < min_correlation:
            report["review"].append("low correlation")
    else:
        a = tf.imread(labels)
        if a.shape != image.shape:
            raise ValueError("Labels and fluorescence grids must match")
        validate(a)
        a = map_grid(a.astype(np.uint8), side, mode, 0)
        report["starting_labels"] = Path(labels).name
    validate(a)
    history = [a]
    for _ in range(iterations):
        b = split_merge.propose(a, im)[0]
        validate(b)
        changed = int(np.count_nonzero(b != a))
        report["changed_voxels_split_merge"].append(changed)
        if not changed:
            break
        if any(np.array_equal(b, prev) for prev in history):
            report["review"].append("split and merge repeated state")
            break
        history.append(b)
        a = b
    else:
        report["review"].append("split and merge pass limit")
    b = redistribution.redistribute(a, im)[0]
    report["changed_voxels_redistribution"] = int(np.count_nonzero(b != a))
    final = native(b).astype(np.uint8)
    validate(final)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        work = Path(tmp) / "result"
        work.mkdir()
        if save_warp and warp is not None:
            np.savez_compressed(work / "warp.npz", **warp)
        export.save(work, input.stem, image, final, spacing, report, fiji)
        work.rename(out)
    return report
