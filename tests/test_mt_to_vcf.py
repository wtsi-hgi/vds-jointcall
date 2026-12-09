"""Focused CLI, sample-selection, and real Hail export checks."""

from __future__ import annotations

import contextlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import hail as hl

SCRIPT = Path(__file__).resolve().parents[1] / "mt-to-vcf.py"
SPEC = importlib.util.spec_from_file_location("mt_to_vcf", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
exporter = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = exporter
SPEC.loader.exec_module(exporter)


class ArgumentTests(unittest.TestCase):
    def test_defaults_and_new_options(self) -> None:
        config = exporter.parse_args(["input.mt", "output.vcf.bgz"])
        self.assertIsNone(config.samples)
        self.assertIsNone(config.blacklist)
        self.assertFalse(config.single_vcf)
        self.assertEqual(config.num_partitions, 500)
        config = exporter.parse_args(
            ["input.mt", "output.vcf.bgz", "--samples", "include.txt", "--blacklist", "exclude.txt", "--single-vcf"]
        )
        self.assertEqual(config.samples, "include.txt")
        self.assertEqual(config.blacklist, "exclude.txt")
        self.assertTrue(config.single_vcf)

    def test_removed_option_and_invalid_partition_counts(self) -> None:
        for options in (["--sample-id", "sample-A"], ["--num-partitions", "0"], ["--num-partitions", "-1"]):
            with (
                self.subTest(options=options),
                contextlib.redirect_stderr(io.StringIO()),
                self.assertRaises(SystemExit),
            ):
                exporter.parse_args(["input.mt", "output.vcf.bgz", *options])


class ExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.workspace = tempfile.TemporaryDirectory(prefix="mt-to-vcf-tests-")
        root = Path(cls.workspace.name)
        hl.init(master="local[2]", default_reference="GRCh38", quiet=True, log=str(root / "hail.log"))
        mt = hl.utils.range_matrix_table(4, 3, n_partitions=2)
        mt = mt.key_rows_by(locus=hl.locus("chr1", mt.row_idx + 1), alleles=["A", "C"])
        mt = mt.key_cols_by(s=hl.literal(["sample-C", "sample-A", "sample-B"])[mt.col_idx])
        mt = mt.annotate_rows(gvcf_info=hl.struct(dummy=1), info=hl.struct(AC=[1]))
        cls.mt = mt.annotate_entries(GT=hl.if_else((mt.row_idx == 0) & (mt.col_idx == 2), hl.call(0, 1), hl.call(0, 0)))

    @classmethod
    def tearDownClass(cls) -> None:
        hl.stop()
        cls.workspace.cleanup()

    def setUp(self) -> None:
        self.directory = tempfile.TemporaryDirectory(dir=self.workspace.name)
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)

    def sample_file(self, name: str, content: str) -> str:
        path = self.root / name
        path.write_text(content, encoding="utf-8")
        return str(path)

    def config(self, *options: str, output: Path | None = None):
        return exporter.parse_args([str(self.root / "input.mt"), str(output or self.root / "output.vcf.bgz"), *options])

    def selected_samples(self, *options: str, mt=None) -> list[str]:
        with (
            mock.patch.object(hl, "read_matrix_table", return_value=self.mt if mt is None else mt),
            mock.patch.object(hl, "export_vcf") as write,
        ):
            exporter.export_vcf(self.config(*options))
        write.assert_called_once()
        selected = write.call_args.args[0]
        self.assertEqual(selected.count_rows(), 4)
        self.assertNotIn("gvcf_info", selected.row)
        expected_mode = None if "--single-vcf" in options else "header_per_shard"
        self.assertEqual(write.call_args.kwargs["parallel"], expected_mode)
        return selected.s.collect()

    def assert_preexport_error(self, *options: str, mt=None, message: str = ".") -> None:
        output = self.root / "existing.vcf.bgz"
        output.write_text("preserve this output", encoding="utf-8")
        with (
            mock.patch.object(exporter, "init_hail"),
            mock.patch.object(hl, "read_matrix_table", return_value=self.mt if mt is None else mt),
            mock.patch.object(hl, "export_vcf") as write,
            self.assertLogs(exporter.LOGGER, level="ERROR") as logs,
        ):
            result = exporter.main([str(self.root), str(output), "--overwrite", *options])
        self.assertEqual(result, 1)
        self.assertRegex("\n".join(logs.output), message)
        write.assert_not_called()
        self.assertEqual(output.read_text(encoding="utf-8"), "preserve this output")

    def test_default_and_single_file_keep_all_samples(self) -> None:
        for options in ((), ("--single-vcf",)):
            with self.subTest(options=options):
                self.assertEqual(self.selected_samples(*options), ["sample-C", "sample-A", "sample-B"])

    def test_include_deduplicates_strips_blanks_and_preserves_matrix_order(self) -> None:
        samples = self.sample_file("include.txt", " sample-A \n\nsample-C\nsample-A\n")
        self.assertEqual(self.selected_samples("--samples", samples), ["sample-C", "sample-A"])

    def test_blacklist_warns_for_missing_ids_and_excludes_present_ids(self) -> None:
        blacklist = self.sample_file("blacklist.txt", "sample-A\nmissing-Z\nmissing-Z\nmissing-A\n")
        with self.assertLogs(exporter.LOGGER, level="WARNING") as logs:
            actual = self.selected_samples("--blacklist", blacklist)
        self.assertEqual(actual, ["sample-C", "sample-B"])
        warning = "\n".join(logs.output)
        self.assertIn("missing-A", warning)
        self.assertIn("missing-Z", warning)
        self.assertEqual(warning.count("missing-Z"), 1)
        self.assertLess(warning.index("missing-A"), warning.index("missing-Z"))

    def test_combined_lists_validate_against_original_samples(self) -> None:
        samples = self.sample_file("include.txt", "sample-A\nsample-C\n")
        blacklist = self.sample_file("blacklist.txt", "sample-A\nsample-B\n")
        with mock.patch.object(exporter.LOGGER, "warning") as warning:
            actual = self.selected_samples("--samples", samples, "--blacklist", blacklist)
        warning.assert_not_called()
        self.assertEqual(actual, ["sample-C"])

    def test_missing_requested_sample_is_fatal_even_when_blacklisted(self) -> None:
        samples = self.sample_file("include.txt", "sample-A\nmissing\n")
        blacklist = self.sample_file("blacklist.txt", "missing\n")
        self.assert_preexport_error("--samples", samples, "--blacklist", blacklist, message="missing")

    def test_empty_include_and_empty_selections_fail(self) -> None:
        empty = self.sample_file("empty.txt", " \n\n")
        all_samples = self.sample_file("all.txt", "sample-C\nsample-A\nsample-B\n")
        one = self.sample_file("one.txt", "sample-A\n")
        for options in (("--samples", empty), ("--blacklist", all_samples), ("--samples", one, "--blacklist", one)):
            with self.subTest(options=options):
                self.assert_preexport_error(*options)
        self.assert_preexport_error(mt=self.mt.filter_cols(False))

    def test_empty_blacklist_and_file_uri(self) -> None:
        empty = self.sample_file("empty.txt", "\n")
        self.assertEqual(self.selected_samples("--blacklist", Path(empty).as_uri()), self.mt.s.collect())

    def test_unreadable_list_and_incompatible_keys_fail(self) -> None:
        self.assert_preexport_error("--samples", str(self.root / "absent.txt"))
        self.assert_preexport_error(mt=self.mt.key_cols_by("col_idx"))
        self.assert_preexport_error(mt=self.mt.key_cols_by(s=self.mt.col_idx))

    def test_existing_local_destination_is_refused_without_overwrite(self) -> None:
        for directory in (False, True):
            with self.subTest(directory=directory):
                output = self.root / ("existing-folder" if directory else "existing-file.vcf.bgz")
                if directory:
                    output.mkdir()
                else:
                    output.touch()
                with self.assertRaises(FileExistsError):
                    exporter.validate_paths(self.config(output=output))

    def test_real_exports_match_and_overwrite_cleans_stale_shards(self) -> None:
        samples = self.sample_file("include.txt", "sample-A\nsample-C\n")
        outputs = [self.root / "shards.vcf.bgz", self.root / "single.vcf.bgz"]
        results = []
        for single, output in zip((False, True), outputs, strict=True):
            options = ["--samples", samples]
            if single:
                options.append("--single-vcf")
            config = self.config(*options, output=output)
            exporter.validate_paths(config)
            with mock.patch.object(hl, "read_matrix_table", return_value=self.mt):
                exporter.export_vcf(config)
            if single:
                self.assertTrue(output.is_file())
                paths = [str(output)]
            else:
                self.assertTrue(output.is_dir())
                paths = [str(path) for path in sorted(output.glob("part-*"))]
                self.assertEqual(len(paths), 2)
                for path in paths:
                    with hl.hadoop_open(Path(path).as_uri()) as stream:
                        self.assertTrue(any(line.startswith("#CHROM") for line in stream))
            imported = hl.import_vcf(paths, reference_genome="GRCh38")
            self.assertEqual(imported.s.collect(), ["sample-C", "sample-A"])
            self.assertEqual(imported.count_rows(), 4)
            results.append(imported.entries().select("GT").collect())

            stale = output / "stale.vcf.bgz" if not single else None
            if stale is not None:
                stale.write_text("stale", encoding="utf-8")
            config = self.config(*options, "--overwrite", output=output)
            exporter.validate_paths(config)
            with mock.patch.object(hl, "read_matrix_table", return_value=self.mt):
                exporter.export_vcf(config)
            if stale is not None:
                self.assertFalse(stale.exists())
        self.assertEqual(results[0], results[1])
        self.assertTrue(all(entry.GT == hl.Call([0, 0]) for entry in results[0]))


if __name__ == "__main__":
    unittest.main()
