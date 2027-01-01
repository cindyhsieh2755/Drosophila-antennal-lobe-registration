import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import tifffile as tf
from al_segment import atlas, export
from al_segment.geometry import SHAPE, sp
from al_segment.preprocessing import map_grid, restore, validate, read
from al_segment.pipeline import segment


class Release(unittest.TestCase):
    def test_atlas(self):
        a = atlas.load()
        self.assertEqual(list(a["names"]), [r["name"] for r in atlas.labels()])
        self.assertEqual(len(a["names"]), 58)
        self.assertEqual(set(a["faces_id_abc"][:, 0]), set(range(1, 59)))

    def test_palette(self):
        rows = atlas.labels()
        self.assertEqual([int(r["id"]) for r in rows], list(range(1, 59)))
        colors = [bytes.fromhex(r["color"][1:]) for r in rows]
        self.assertEqual(len(set(colors)), 58)
        self.assertTrue(all(len(c) == 3 and any(c) for c in colors))

    def test_side_and_crop(self):
        for mode, shape in [("aligned", SHAPE), ("cropped", (*SHAPE[:2], 200))]:
            a = np.zeros(shape, np.uint8)
            a[3, 10, 50] = 1
            for side in ["left", "right"]:
                b = map_grid(a, side, mode, 0)
                self.assertTrue(np.array_equal(a, restore(b, shape, side, mode)))

    def test_guardrails(self):
        with self.assertRaises(ValueError):
            validate(np.arange(56))
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(FileExistsError):
                segment("missing.tif", tmp)
            path = Path(tmp) / "raw.tif"
            tf.imwrite(path, np.zeros((6, 20, 20), np.uint8), metadata={"axes": "ZYX"})
            with self.assertRaises(ValueError):
                read(path)

    def test_multichannel_guide(self):
        report = {
            "input": "brain A.ome.tif",
            "side": "left",
            "channel": 2,
            "review": ["low correlation", "VP5"],
        }
        guide = export._fiji_guide("brain A.ome", report)
        for text in (
            "labels_brain A.ome.tif",
            "channel 2 (one-based)",
            "brain A.ome.tif",
            "Split Channels",
            "left",
            "low correlation, VP5",
        ):
            self.assertIn(text, guide)

    def test_relative_fiji_path(self):
        # Both Java processes run in a temporary directory outside the Fiji tree.
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            root = Path(tmp).resolve().relative_to(Path.cwd().resolve())
            home = root / "local Fiji"
            (home / "jars").mkdir(parents=True)
            (home / "jars" / "ij-1.test.jar").touch()
            java = home / "java" / "bin"
            java.mkdir(parents=True)
            compiler = java / ("javac.exe" if os.name == "nt" else "javac")
            compiler.touch()
            table = root / "table.csv"
            table.touch()

            def fake_java(args, *, cwd, check):
                self.assertTrue(check)
                self.assertTrue(Path(args[0]).is_absolute())
                self.assertEqual(Path(args[0]).parent, java.resolve())
                if args[0] != compiler.resolve():
                    self.assertTrue((cwd / "centroids.csv").exists())
                    for key in ("centroids", "surfaces"):
                        (cwd / f"{key}.zip").touch()

            with patch(
                "al_segment.export.subprocess.run", side_effect=fake_java
            ) as run:
                export.rois(home, np.zeros((3, 4, 5), np.uint8), table, root, "sample")
                self.assertEqual(run.call_count, 2)
            for key in ("centroids", "surfaces"):
                self.assertTrue((root / f"{key}_sample.zip").exists())

    def test_refinement_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            labels = np.zeros(SHAPE, np.uint8)
            labels[0, 0, :59] = np.arange(59)
            tf.imwrite(root / "labels.tif", labels, photometric="minisblack")
            with (
                patch(
                    "al_segment.pipeline.read",
                    return_value=(np.ones(SHAPE, np.uint8), sp),
                ),
                patch(
                    "al_segment.pipeline.split_merge.propose", return_value=(labels,)
                ),
                patch(
                    "al_segment.pipeline.redistribution.redistribute",
                    return_value=(labels,),
                ),
                patch("al_segment.pipeline.export.save"),
            ):
                report = segment(
                    root / "raw.tif", root / "out", labels=root / "labels.tif"
                )
            self.assertEqual(report["changed_voxels_split_merge"], [0])
            self.assertEqual(report["changed_voxels_redistribution"], 0)

    def test_fiji(self):
        a = np.zeros((10, 40, 80), np.uint8)
        for i in range(58):
            y, x = divmod(i, 10)
            a[2:8, y * 6 : y * 6 + 5, x * 7 : x * 7 + 5] = i + 1
        validate(a)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            report = {"input": "sample.tiff", "side": "right", "review": []}
            export.save(p, "sample", a * 2, a, sp, report, None)
            self.assertEqual(
                {item.name for item in p.iterdir()},
                {
                    "README.txt",
                    "qc.json",
                    "preview.png",
                    "labels_sample.tif",
                    "surfaces_sample.tif",
                    "centroids_sample.csv",
                },
            )
            guide = (p / "README.txt").read_text(encoding="utf-8")
            self.assertIn("labels_sample.tif", guide)
            self.assertIn("centroids_sample.csv", guide)
            self.assertIn("original grayscale stack sample.tiff", guide)
            self.assertIn("Save revision", guide)
            self.assertNotIn("Split Channels", guide)
            path = p / "labels_sample.tif"
            with tf.TiffFile(path) as t:
                self.assertTrue(t.is_imagej)
                self.assertTrue(np.array_equal(t.asarray(), a))
                self.assertEqual(t.pages[0].colormap.shape, (3, 256))
                for row in atlas.labels():
                    rgb = list(bytes.fromhex(row["color"][1:]))
                    self.assertEqual(
                        (t.pages[0].colormap[:, int(row["id"])] // 257).tolist(), rgb
                    )
            edges = tf.imread(p / "surfaces_sample.tif")
            self.assertTrue(np.all((edges == 0) | (edges == a)))
            self.assertEqual(
                len((p / "centroids_sample.csv").read_text().splitlines()), 59
            )
