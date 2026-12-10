"""CLI checks and real-Hail regression tests for BED region filtering."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import hail as hl

SCRIPT = Path(__file__).resolve().parents[1] / "vds-to-mt.py"
SPEC = importlib.util.spec_from_file_location("vds_to_mt_regions", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
exporter = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = exporter
SPEC.loader.exec_module(exporter)


class UnitTests(unittest.TestCase):
    def test_regions_option_and_default(self) -> None:
        self.assertIsNone(exporter.parse_args(["in.vds", "out.mt"]).regions)
        for path in ("regions.bed", "regions.bed.bgz", "gs://bucket/regions.bed.bgz"):
            with self.subTest(path=path):
                self.assertEqual(exporter.parse_args(["in.vds", "out.mt", "--regions", path]).regions, path)

    def test_invalid_local_regions_preserve_existing_output(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source, output = root / "input.vds", root / "output.mt"
            source.mkdir()
            output.mkdir()
            sentinel = output / "sentinel"
            sentinel.touch()
            for regions, error in ((root / "missing.bed", FileNotFoundError), (root, IsADirectoryError)):
                with self.subTest(regions=regions):
                    config = exporter.parse_args([str(source), str(output), "--regions", str(regions), "--overwrite"])
                    with self.assertRaises(error):
                        exporter.validate_paths(config)
                    self.assertTrue(sentinel.exists())


def build_vds() -> hl.vds.VariantDataset:
    var = hl.utils.range_matrix_table(9, 2, n_partitions=2)
    var = var.key_rows_by(
        locus=hl.locus(hl.if_else(var.row_idx == 8, "chr2", "chr1"), hl.if_else(var.row_idx == 8, 10, var.row_idx + 9)),
        alleles=hl.case()
        .when(var.row_idx == 0, ["AA", "A"])
        .when(var.row_idx == 3, ["A", "C", "G"])
        .default(["A", "C"]),
    )
    var = var.key_cols_by(s=hl.str(var.col_idx))
    var = var.annotate_entries(LA=[0, 1], LGT=hl.if_else(var.row_idx == 4, hl.call(0, 0), hl.call(0, 1)))
    # Sample 1 is represented only by reference blocks, beginning before every selected interval.
    var = var.filter_entries(var.col_idx == 0).select_rows().select_cols().select_globals()
    ref = hl.utils.range_matrix_table(2, 2, n_partitions=1)
    ref = ref.key_rows_by(locus=hl.locus(hl.if_else(ref.row_idx == 0, "chr1", "chr2"), 1))
    ref = ref.key_cols_by(s=hl.str(ref.col_idx))
    ref = ref.annotate_entries(LEN=100).select_rows().select_cols().select_globals()
    return hl.vds.VariantDataset(ref, var)


class HailTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.workspace = tempfile.TemporaryDirectory(prefix="vds-regions-tests-")
        cls.root = Path(cls.workspace.name)
        hl.init(master="local[2]", quiet=True, log=str(cls.root / "hail.log"), tmp_dir=str(cls.root / "tmp"))
        hl.default_reference("GRCh38")
        cls.vds = build_vds()

    @classmethod
    def tearDownClass(cls) -> None:
        hl.stop()
        cls.workspace.cleanup()

    def config(self, *args: str):
        return exporter.parse_args(["in.vds", "out.mt", "--no-annotations", *args])

    def bed(self, text: str) -> Path:
        path = self.root / f"{self._testMethodName}.bed"
        path.write_text(text)
        return path

    def test_boundaries_overlap_duplicates_and_existing_filters(self) -> None:
        path = self.bed("chr1\t9\t12\nchr1\t10\t13\nchr1\t9\t12\n")
        with self.assertLogs(exporter.LOGGER, level="INFO") as logs:
            mt = exporter.dense_mt_from_vds(self.vds, self.config("--regions", str(path), "--count_variants"))
        self.assertTrue(any("after regions filter: 4" in line for line in logs.output))
        self.assertEqual([row.locus.position for row in mt.rows().collect()], [10, 11, 12])
        biallelic = exporter.dense_mt_from_vds(self.vds, self.config("--regions", str(path), "--max-alleles", "2"))
        self.assertEqual([row.locus.position for row in biallelic.rows().collect()], [10, 11])

    def test_single_base_and_reference_block_outside_regions(self) -> None:
        path = self.bed("chr1\t9\t10\n")
        for has_max_length in (False, True):
            with self.subTest(ref_block_max_length=has_max_length):
                ref = self.vds.reference_data
                if has_max_length:
                    ref = ref.annotate_globals(ref_block_max_length=100)
                vds = hl.vds.VariantDataset(ref, self.vds.variant_data)
                with self.assertLogs(exporter.LOGGER, level="INFO") as logs:
                    mt = exporter.dense_mt_from_vds(vds, self.config("--regions", path.as_uri()))
                status = "present" if has_max_length else "absent"
                self.assertTrue(any(f"ref_block_max_length: {status}" in line for line in logs.output))
                self.assertTrue(any("BED loaded and persisted: 1 intervals" in line for line in logs.output))
                entries = mt.entries().collect()
                self.assertEqual(
                    [(entry.locus.position, entry.s, str(entry.GT)) for entry in entries],
                    [(10, "0", "0/1"), (10, "1", "0/0")],
                )

    def test_schema_inspection_does_not_materialize_regions(self) -> None:
        path = self.bed("chr1\t9\t10\n")
        with mock.patch.object(hl.Table, "persist", side_effect=AssertionError("BED must remain lazy")):
            mt = exporter.dense_mt_from_vds(self.vds, self.config("--regions", str(path)), check_sb_format=False)
        self.assertIn("GT", mt.entry)

    def test_no_matching_variants(self) -> None:
        path = self.bed("chr1\t100\t101\n")
        mt = exporter.dense_mt_from_vds(self.vds, self.config("--regions", str(path)))
        self.assertEqual(mt.count(), (0, 2))

    def test_bgzip_input_and_written_matrix_table(self) -> None:
        regions = self.root / "regions.bed.bgz"
        hl.Table.parallelize([hl.Struct(contig="chr1", start=9, end=10)]).export(str(regions), header=False)
        source, output = self.root / "input.vds", self.root / "output.mt"
        self.vds.write(str(source))
        config = exporter.parse_args([str(source), str(output), "--regions", str(regions), "--no-annotations"])
        exporter.write_matrix_table(config)
        mt = hl.read_matrix_table(str(output))
        self.assertEqual(mt.count(), (1, 2))
        self.assertEqual(mt.rows().collect()[0].locus, hl.Locus("chr1", 10, reference_genome="GRCh38"))

    def test_no_regions_keeps_existing_behavior(self) -> None:
        mt = exporter.dense_mt_from_vds(self.vds, self.config())
        self.assertEqual(
            [(row.locus.contig, row.locus.position) for row in mt.rows().collect()],
            [("chr1", p) for p in (9, 10, 11, 12, 14, 15, 16)] + [("chr2", 10)],
        )
