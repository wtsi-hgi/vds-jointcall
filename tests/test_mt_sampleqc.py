"""Unit checks and small real-Hail integration checks for per-sample QC."""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import hail as hl
import numpy as np
import pandas as pd
from bokeh.embed import json_item
from bokeh.models import GlyphRenderer, Quad

SCRIPT = Path(__file__).resolve().parents[1] / "mt-sampleqc.py"
SPEC = importlib.util.spec_from_file_location("mt_sampleqc", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
sampleqc = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = sampleqc
SPEC.loader.exec_module(sampleqc)


class UnitTests(unittest.TestCase):
    def setUp(self) -> None:
        self.directory = tempfile.TemporaryDirectory(prefix="mt-sampleqc-unit-")
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.input_mt = self.root / "input.mt"
        self.input_mt.mkdir()
        self.output = self.root / "output"

    def config(self, *options: str):
        return sampleqc.parse_args([str(self.input_mt), str(self.output), *options])

    @staticmethod
    def dataframe() -> pd.DataFrame:
        return pd.DataFrame(
            {
                "s": ["sample-A", "sample-B"],
                "n_snp": [2, 0],
                "n_indel": [1, 0],
                "mean_gq": [20.5, np.nan],
                "n_called": [3, 0],
                "n_not_called": [0, 3],
                "r_ti_tv": [1.0, np.nan],
                "r_het_hom_var": [2.0, np.nan],
            }
        )

    @staticmethod
    def bin_counts(plot) -> np.ndarray:
        histograms = [
            renderer
            for renderer in plot.renderers
            if isinstance(renderer, GlyphRenderer) and isinstance(renderer.glyph, Quad)
        ]
        if len(histograms) != 1:
            raise AssertionError(f"Expected one histogram renderer, found {len(histograms)}")
        renderer = histograms[0]
        top = renderer.glyph.top
        if isinstance(top, str):
            return np.asarray(renderer.data_source.data[top])
        return np.asarray(renderer.data_source.data[top.field])

    def test_cli_defaults_and_explicit_options(self) -> None:
        config = self.config()
        self.assertEqual(config.input_mt, str(self.input_mt))
        self.assertEqual(config.output_dir, self.output)
        self.assertEqual(config.bins, 50)
        self.assertFalse(config.overwrite)
        config = self.config("--bins", "12", "--tmp-dir", "gs://bucket/tmp", "-M", "4g", "--overwrite")
        self.assertEqual(config.bins, 12)
        self.assertEqual(config.tmp_dir, "gs://bucket/tmp")
        self.assertEqual(config.spark_memory, "4g")
        self.assertTrue(config.overwrite)

    def test_invalid_bin_counts_fail_argument_parsing(self) -> None:
        for value in ("0", "-1", "1.5", "invalid"):
            with (
                self.subTest(value=value),
                contextlib.redirect_stderr(io.StringIO()),
                self.assertRaises(SystemExit),
            ):
                self.config("--bins", value)

    def test_missing_input_and_remote_output_are_rejected(self) -> None:
        with self.assertRaises((ValueError, FileNotFoundError)):
            sampleqc.validate_paths(sampleqc.parse_args([str(self.root / "missing.mt"), str(self.output)]))
        with self.assertRaises((ValueError, SystemExit)), contextlib.redirect_stderr(io.StringIO()):
            config = sampleqc.parse_args([str(self.input_mt), "gs://bucket/qc-output"])
            sampleqc.validate_paths(config)

    def test_existing_output_requires_overwrite_and_preflight_does_not_create_directory(self) -> None:
        sampleqc.validate_paths(self.config())
        self.assertFalse(self.output.exists())
        self.output.mkdir()
        for name in ("sample_qc.tsv", "sample_qc_histograms.html"):
            with self.subTest(name=name):
                existing = self.output / name
                existing.write_text("preserve", encoding="utf-8")
                with self.assertRaises(FileExistsError):
                    sampleqc.validate_paths(self.config())
                self.assertEqual(existing.read_text(encoding="utf-8"), "preserve")
                sampleqc.validate_paths(self.config("--overwrite"))
                existing.unlink()

    def test_histogram_counts_include_edges_and_exclude_undefined_values(self) -> None:
        plot = sampleqc.make_histogram([0.0, 0.5, 1.0, None, np.nan, np.inf, -np.inf], "mean_gq", 2)
        np.testing.assert_array_equal(self.bin_counts(plot), [1, 2])
        self.assertEqual(plot.xaxis[0].axis_label, "mean_gq")
        self.assertEqual(plot.yaxis[0].axis_label.lower(), "number of samples")
        self.assertIn("3 plotted", plot.title.text)
        self.assertIn("4 missing/undefined", plot.title.text)
        self.assertGreaterEqual(plot.yaxis[0].ticker.min_interval, 1)

    def test_constant_and_single_sample_histograms_retain_samples(self) -> None:
        for values in ([5.0], [5.0, 5.0, 5.0], [0.0, 0.0]):
            with self.subTest(values=values):
                plot = sampleqc.make_histogram(values, "n_snp", 10)
                self.assertEqual(self.bin_counts(plot).sum(), len(values))

    def test_all_undefined_histogram_has_no_positive_bins(self) -> None:
        plot = sampleqc.make_histogram([None, np.nan], "r_ti_tv", 10)
        histograms = [
            renderer
            for renderer in plot.renderers
            if isinstance(renderer, GlyphRenderer) and isinstance(renderer.glyph, Quad)
        ]
        if histograms:
            self.assertEqual(self.bin_counts(plot).sum(), 0)
        self.assertIn("No defined values", json.dumps(json_item(plot)))

    def test_outputs_round_trip_and_offline_report_preserve_other_files(self) -> None:
        self.output.mkdir()
        unrelated = self.output / "notes.txt"
        unrelated.write_text("keep me", encoding="utf-8")
        frame = self.dataframe()
        sampleqc.write_outputs(frame, self.config())
        table = self.output / "sample_qc.tsv"
        restored = pd.read_csv(table, sep="\t")
        pd.testing.assert_frame_equal(restored, frame)
        self.assertIn("NA", table.read_text(encoding="utf-8"))
        report = (self.output / "sample_qc_histograms.html").read_text(encoding="utf-8")
        self.assertIn("Bokeh", report)
        self.assertNotIn('<script src="', report)
        for metric in sampleqc.METRICS:
            self.assertIn(metric, report)
        sampleqc.write_outputs(frame, self.config("--overwrite"))
        self.assertEqual(unrelated.read_text(encoding="utf-8"), "keep me")

    def test_output_conflict_prevents_hail_startup_and_preserves_files(self) -> None:
        self.output.mkdir()
        table = self.output / "sample_qc.tsv"
        table.write_text("existing table", encoding="utf-8")
        with (
            mock.patch.object(sampleqc, "init_hail") as initialize,
            mock.patch.object(sampleqc, "write_outputs") as write,
            self.assertLogs(sampleqc.LOGGER, level="ERROR"),
        ):
            status = sampleqc.main([str(self.input_mt), str(self.output)])
        self.assertEqual(status, 1)
        initialize.assert_not_called()
        write.assert_not_called()
        self.assertEqual(table.read_text(encoding="utf-8"), "existing table")

    def test_nullable_hail_dataframe_can_be_plotted_and_saved(self) -> None:
        dtypes = {
            "s": "string",
            "n_snp": "Int64",
            "n_indel": "Int64",
            "mean_gq": "Float64",
            "n_called": "Int64",
            "n_not_called": "Int64",
            "r_ti_tv": "Float64",
            "r_het_hom_var": "Float64",
        }
        frame = self.dataframe().astype(dtypes)
        sampleqc.write_outputs(frame, self.config())
        restored = pd.read_csv(self.output / "sample_qc.tsv", sep="\t").astype(dtypes)
        pd.testing.assert_frame_equal(restored, frame)
        plot = sampleqc.make_histogram(frame.mean_gq, "mean_gq", 5)
        self.assertEqual(self.bin_counts(plot).sum(), 1)
        self.assertIn("1 missing/undefined", plot.title.text)

    def test_failed_calculation_preserves_outputs_even_with_overwrite(self) -> None:
        self.output.mkdir()
        paths = [self.output / name for name in ("sample_qc.tsv", "sample_qc_histograms.html")]
        for path in paths:
            path.write_text("existing output", encoding="utf-8")
        with (
            mock.patch.object(sampleqc, "init_hail"),
            mock.patch.object(hl, "read_matrix_table", return_value=mock.sentinel.matrix_table),
            mock.patch.object(sampleqc, "calculate_sample_qc", side_effect=ValueError("invalid sample IDs")),
            mock.patch.object(sampleqc, "write_outputs") as write,
            mock.patch.object(hl, "stop") as stop,
            self.assertLogs(sampleqc.LOGGER, level="ERROR") as logs,
        ):
            status = sampleqc.main([str(self.input_mt), str(self.output), "--overwrite"])
        self.assertEqual(status, 1)
        self.assertIn("invalid sample IDs", "\n".join(logs.output))
        write.assert_not_called()
        stop.assert_called_once()
        for path in paths:
            self.assertEqual(path.read_text(encoding="utf-8"), "existing output")


class HailIntegrationTests(unittest.TestCase):
    """Run these in a configured environment; no local-network workaround is used."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.directory = tempfile.TemporaryDirectory(prefix="mt-sampleqc-hail-")
        cls.addClassCleanup(cls.directory.cleanup)
        root = Path(cls.directory.name)
        hl.init(backend="local", log=str(root / "hail.log"), tmp_dir=str(root / "hail-tmp"), quiet=True)
        cls.addClassCleanup(hl.stop)
        mt = hl.utils.range_matrix_table(7, 3, n_partitions=2)
        mt = mt.key_rows_by(
            locus=hl.locus("1", mt.row_idx + 1, reference_genome="GRCh37"),
            alleles=hl.literal(
                [["A", "G"], ["A", "C"], ["A", "AT"], ["AT", "A"], ["A", "C", "AT"], ["C", "T"], ["A", "*"]]
            )[mt.row_idx],
        )
        mt = mt.key_cols_by(s=hl.literal(["sample-B", "sample-A", "sample-missing"])[mt.col_idx])
        calls = hl.literal(
            [
                [hl.Call([1, 1]), hl.Call([0, 1]), None],
                [hl.Call([0, 1]), hl.Call([1, 1]), None],
                [hl.Call([0, 1]), hl.Call([0, 0]), None],
                [None, hl.Call([1, 1]), None],
                [hl.Call([1, 2]), hl.Call([0, 2]), None],
                [hl.Call([1]), hl.Call([0]), None],
                [hl.Call([0, 0]), None, None],
            ],
            hl.tarray(hl.tarray(hl.tcall)),
        )
        qualities = hl.literal(
            [
                [10, 5, None],
                [20, 15, None],
                [None, 25, None],
                [70, 35, None],
                [40, 45, None],
                [50, 55, None],
                [60, 65, None],
            ],
            hl.tarray(hl.tarray(hl.tint32)),
        )
        cls.mt = mt.annotate_entries(GT=calls[mt.row_idx][mt.col_idx], GQ=qualities[mt.row_idx][mt.col_idx])

    def test_known_allele_counts_quality_and_ratios(self) -> None:
        result = sampleqc.calculate_sample_qc(self.mt)
        self.assertEqual(result.columns.tolist(), ["s", *sampleqc.METRICS])
        self.assertEqual(result.s.tolist(), ["sample-A", "sample-B", "sample-missing"])
        indexed = result.set_index("s")
        expected = {
            "sample-A": {
                "n_snp": 3,
                "n_indel": 3,
                "mean_gq": 35.0,
                "n_called": 6,
                "n_not_called": 1,
                "r_ti_tv": 0.5,
                "r_het_hom_var": 1.0,
            },
            "sample-B": {
                "n_snp": 5,
                "n_indel": 2,
                "mean_gq": 250 / 6,
                "n_called": 6,
                "n_not_called": 1,
                "r_ti_tv": 1.5,
                "r_het_hom_var": 1.5,
            },
        }
        for sample, metrics in expected.items():
            for metric, value in metrics.items():
                with self.subTest(sample=sample, metric=metric):
                    self.assertAlmostEqual(indexed.loc[sample, metric], value)
        missing = indexed.loc["sample-missing"]
        for metric in ("n_snp", "n_indel", "n_called"):
            self.assertEqual(missing[metric], 0)
        self.assertEqual(missing.n_not_called, 7)
        for metric in ("mean_gq", "r_ti_tv", "r_het_hom_var"):
            self.assertTrue(pd.isna(missing[metric]))
        self.assertTrue((result.n_called + result.n_not_called == 7).all())

    def test_filtered_entries_count_as_uncalled_and_are_excluded_from_quality(self) -> None:
        mt = self.mt.filter_entries(~((self.mt.row_idx == 1) & (self.mt.s == "sample-A")))
        result = sampleqc.calculate_sample_qc(mt).set_index("s").loc["sample-A"]
        self.assertEqual(result.n_called, 5)
        self.assertEqual(result.n_not_called, 2)
        self.assertEqual(result.n_snp, 1)
        self.assertEqual(result.n_indel, 3)
        self.assertAlmostEqual(result.mean_gq, 230 / 6)
        self.assertTrue(pd.isna(result.r_ti_tv))
        self.assertEqual(result.r_het_hom_var, 2)

    def test_numeric_gq_is_not_rounded(self) -> None:
        mt = self.mt.annotate_entries(GQ=hl.float64(self.mt.GQ) / 2)
        result = sampleqc.calculate_sample_qc(mt).set_index("s")
        self.assertAlmostEqual(result.loc["sample-A", "mean_gq"], 17.5)
        self.assertAlmostEqual(result.loc["sample-B", "mean_gq"], 125 / 6)

    def test_invalid_schemas_are_rejected(self) -> None:
        incompatible = (
            self.mt.drop("GT"),
            self.mt.annotate_entries(GT=hl.int32(1)),
            self.mt.drop("GQ"),
            self.mt.annotate_entries(GQ="invalid"),
            self.mt.key_rows_by("row_idx"),
            self.mt.key_cols_by("col_idx"),
            self.mt.key_cols_by(s=self.mt.col_idx),
        )
        for index, mt in enumerate(incompatible):
            with self.subTest(case=index), self.assertRaises(ValueError):
                sampleqc.validate_matrix_table(mt)

    def test_empty_datasets_and_invalid_sample_ids_are_rejected(self) -> None:
        incompatible = (
            self.mt.filter_rows(False),
            self.mt.filter_cols(False),
            self.mt.key_cols_by(s=hl.str(self.mt.col_idx % 2)),
            self.mt.key_cols_by(s=hl.or_missing(self.mt.col_idx != 0, self.mt.s)),
        )
        for index, mt in enumerate(incompatible):
            with self.subTest(case=index), self.assertRaises(ValueError):
                sampleqc.calculate_sample_qc(mt)


if __name__ == "__main__":
    unittest.main()
