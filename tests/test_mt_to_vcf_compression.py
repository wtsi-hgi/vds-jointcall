"""Compression regression checks; run HailCompressionTests outside the sandbox."""

from __future__ import annotations

import gzip
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import hail as hl

SCRIPT = Path(__file__).resolve().parents[1] / "mt-to-vcf.py"
SPEC = importlib.util.spec_from_file_location("mt_to_vcf_compression", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
exporter = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = exporter
SPEC.loader.exec_module(exporter)


def shard(path: str, *, directory: bool = False):
    return mock.Mock(path=path, is_dir=mock.Mock(return_value=directory))


class CompressionTests(unittest.TestCase):
    def test_parallel_paths_select_bgzf_for_local_and_uri_outputs(self) -> None:
        for path in ("results", "results/", "results.vcf.gz", "s3://bucket/results", "gs://bucket/results/"):
            with self.subTest(path=path):
                config = exporter.parse_args(["input.mt", path])
                self.assertEqual(config.output_path, path.rstrip("/") + ".bgz")
        for path in ("results.bgz", "results.vcf.bgz/", "s3://bucket/results.vcf.bgz"):
            with self.subTest(path=path):
                config = exporter.parse_args(["input.mt", path])
                self.assertEqual(config.output_path, path.rstrip("/"))

    def test_single_vcf_paths_are_preserved(self) -> None:
        for path in ("results.vcf", "results.vcf.gz", "results.vcf.bgz", "s3://bucket/results.vcf.bgz"):
            with self.subTest(path=path):
                config = exporter.parse_args(["input.mt", path, "--single-vcf"])
                self.assertEqual(config.output_path, path)

    def test_local_shards_are_renamed_without_copying_or_changing_bytes(self) -> None:
        with tempfile.TemporaryDirectory(prefix="vcf-compression-unit-") as directory:
            root = Path(directory) / "shards with spaces.bgz"
            root.mkdir()
            original = root / "part-0-random.bgz"
            content = b"compressed shard bytes"
            original.write_bytes(content)
            untouched = ("_SUCCESS", "metadata.json", "part-1.vcf.bgz", "part-2")
            for name in untouched:
                (root / name).write_bytes(b"keep")
            fs = mock.Mock()
            fs.ls.return_value = [shard(path.as_uri()) for path in root.iterdir()]
            fs.ls.return_value.append(shard((root / "part-directory.bgz").as_uri(), directory=True))
            with mock.patch.object(hl, "current_backend", return_value=mock.Mock(fs=fs)):
                exporter.name_vcf_shards(str(root))
            self.assertFalse(original.exists())
            self.assertEqual((root / "part-0-random.vcf.bgz").read_bytes(), content)
            for name in untouched:
                self.assertEqual((root / name).read_bytes(), b"keep")
            fs.copy.assert_not_called()
            fs.remove.assert_not_called()

    def test_uri_shards_are_copied_before_removing_the_original(self) -> None:
        fs = mock.Mock()
        original = "s3://bucket/results.bgz/part-0-random.bgz"
        destination = "s3://bucket/results.bgz/part-0-random.vcf.bgz"
        fs.ls.return_value = [shard(original), shard("s3://bucket/results.bgz/_SUCCESS")]
        with mock.patch.object(hl, "current_backend", return_value=mock.Mock(fs=fs)):
            exporter.name_vcf_shards("s3://bucket/results.bgz")
        self.assertEqual(
            fs.mock_calls,
            [
                mock.call.ls("s3://bucket/results.bgz"),
                mock.call.copy(original, destination),
                mock.call.remove(original),
            ],
        )

    def test_failed_uri_copy_preserves_the_original(self) -> None:
        fs = mock.Mock()
        fs.ls.return_value = [shard("s3://bucket/results.bgz/part-0.bgz")]
        fs.copy.side_effect = OSError("copy failed")
        with (
            mock.patch.object(hl, "current_backend", return_value=mock.Mock(fs=fs)),
            self.assertRaisesRegex(OSError, "copy failed"),
        ):
            exporter.name_vcf_shards("s3://bucket/results.bgz")
        fs.remove.assert_not_called()

    def test_export_compresses_and_names_only_parallel_outputs(self) -> None:
        mt = mock.MagicMock()
        mt.entry = {}
        for single in (False, True):
            with self.subTest(single=single):
                options = ["--single-vcf"] if single else []
                config = exporter.parse_args(["input.mt", "s3://bucket/results", *options])
                with (
                    mock.patch.object(hl, "read_matrix_table", return_value=mt),
                    mock.patch.object(exporter, "select_samples", return_value=mt),
                    mock.patch.object(hl, "export_vcf") as write,
                    mock.patch.object(exporter, "name_vcf_shards") as rename,
                    mock.patch("builtins.print"),
                ):
                    exporter.export_vcf(config)
                write.assert_called_once_with(
                    mt,
                    "s3://bucket/results" + ("" if single else ".bgz"),
                    parallel=None if single else "header_per_shard",
                )
                if single:
                    rename.assert_not_called()
                else:
                    rename.assert_called_once_with(config.output_path)


class HailCompressionTests(unittest.TestCase):
    def test_parallel_shards_have_bgzf_headers_and_round_trip(self) -> None:
        with tempfile.TemporaryDirectory(prefix="vcf-compression-hail-") as directory:
            root = Path(directory)
            hl.init(master="local[2]", quiet=True, log=str(root / "hail.log"))
            try:
                mt = hl.utils.range_matrix_table(4, 2, n_partitions=2)
                mt = mt.key_rows_by(locus=hl.locus("1", mt.row_idx + 1, reference_genome="GRCh37"), alleles=["A", "C"])
                mt = mt.key_cols_by(s=hl.str(mt.col_idx))
                mt = mt.annotate_entries(GT=hl.call(0, 1))
                for folder in ("shards", "shards.vcf.bgz"):
                    with self.subTest(folder=folder):
                        config = exporter.parse_args(["unused.mt", str(root / folder)])
                        with mock.patch.object(hl, "read_matrix_table", return_value=mt):
                            exporter.export_vcf(config)
                        paths = sorted(Path(config.output_path).glob("part-*"))
                        self.assertEqual(len(paths), 2)
                        for path in paths:
                            self.assertTrue(path.name.endswith(".vcf.bgz"))
                            with path.open("rb") as stream:
                                header = stream.read(18)
                            self.assertEqual(header[:4], b"\x1f\x8b\x08\x04")
                            self.assertEqual(header[12:16], b"BC\x02\x00")
                            with gzip.open(path, "rt") as stream:
                                self.assertTrue(any(line.startswith("#CHROM") for line in stream))
                        restored = hl.import_vcf([str(path) for path in paths], reference_genome="GRCh37")
                        self.assertEqual(restored.s.collect(), ["0", "1"])
                        self.assertEqual(restored.count_rows(), 4)
                        self.assertTrue(all(entry["GT"] == hl.Call([0, 1]) for entry in restored.entries().collect()))
            finally:
                hl.stop()


if __name__ == "__main__":
    unittest.main()
