"""Command-line interface for local TIFF processing."""

import argparse
import json
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from . import atlas
from .pipeline import segment


def main():
    p = argparse.ArgumentParser(description=__doc__)
    try:
        release = version("al-segment")
    except PackageNotFoundError:
        release = "uninstalled source tree"
    p.add_argument("--version", action="version", version=f"AL-segment {release}")
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("check-reference", help="Verify offline atlas files")
    for cmd in ("run", "refine", "batch"):
        q = sub.add_parser(cmd)
        q.add_argument(
            "--input",
            required=True,
            type=Path,
            help="Stack, or input directory for batch",
        )
        q.add_argument(
            "--output",
            required=True,
            type=Path,
            help="New result folder, or batch parent",
        )
        if cmd == "refine":
            q.add_argument("--labels", required=True, type=Path)
        else:
            q.add_argument("--no-posterior", dest="posterior", action="store_false")
        q.add_argument(
            "--side", choices=["left", "right"], default="right", help="Image side"
        )
        q.add_argument("--mode", choices=["aligned", "cropped"], default="aligned")
        q.add_argument("--channel", type=int, help="One-based fluorescence channel")
        q.add_argument(
            "--voxel-size",
            nargs=3,
            type=float,
            metavar=("X", "Y", "Z"),
            help="Microns per voxel",
        )
        q.add_argument("--iterations", type=int, default=3, choices=range(1, 9))
        q.add_argument(
            "--min-correlation",
            type=float,
            default=0.7,
            help="Flag weaker fits for review",
        )
        if cmd != "refine":
            q.add_argument(
                "--save-warp",
                action="store_true",
                help="Save registration parameters to warp.npz",
            )
        q.add_argument(
            "--fiji", type=Path, help="Fiji directory for editable ROI export"
        )
    kw = vars(p.parse_args())
    cmd = kw.pop("command")
    if cmd == "check-reference":
        print(json.dumps(atlas.verify(), indent=2))
        return 0
    src, out = kw.pop("input"), kw.pop("output")
    if cmd == "batch":
        if not src.is_dir():
            p.error("Batch input must be a folder")
        paths = sorted(
            x
            for x in src.iterdir()
            if x.is_file() and x.suffix.lower() in (".tif", ".tiff")
        )
        if not paths or len({x.stem.casefold() for x in paths}) != len(paths):
            p.error("Supply TIFFs with unique stems")
    else:
        paths = [src]
    errors = 0
    for path in paths:
        dest = out / path.stem if cmd == "batch" else out
        try:
            report = segment(path, dest, **kw)
            print(dest, "review", report["review"], flush=True)
        except Exception as exc:
            errors += 1
            print(f"{path}: {type(exc).__name__}: {exc}", file=sys.stderr)
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
