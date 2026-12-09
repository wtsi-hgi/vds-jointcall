"""Unit checks and small real-Hail checks for vds-estimate-n-partitions.py and vds-to-mt.py --n-partitions."""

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

ROOT = Path(__file__).resolve().parents[1]


def load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / filename)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


estimator = load("vds_estimate_n_partitions", "vds-estimate-n-partitions.py")
vds_to_mt = estimator.vds_to_mt

N_VARIANTS = 40
N_SAMPLES = 3


def build_vds() -> hl.vds.VariantDataset:
    """40 variant rows at chr1:10,20,...; every 4th row has no non-ref genotype, every 5th has 3 alleles."""
    var = hl.utils.range_matrix_table(N_VARIANTS, N_SAMPLES, n_partitions=8)
    var = var.key_rows_by(
        locus=hl.locus("chr1", (var.row_idx + 1) * 10),
        alleles=hl.if_else(var.row_idx % 5 == 0, ["A", "C", "G"], ["A", "C"]),
    )
    var = var.key_cols_by(s=hl.str(var.col_idx))
    non_ref = (var.row_idx % 4 != 0) & (var.col_idx == var.row_idx % N_SAMPLES)
    var = var.annotate_entries(
        LA=[0, 1],
        LGT=hl.if_else(non_ref, hl.call(0, 1), hl.call(0, 0)),
        LAD=[10, hl.if_else(non_ref, 5, 0)],
        LPL=[hl.if_else(non_ref, 30, 0), hl.if_else(non_ref, 0, 30), 90],
        DP=15,
        GQ=30,
    )
    var = var.select_rows().select_cols().select_globals()

    ref = hl.utils.range_matrix_table(1, N_SAMPLES, n_partitions=1)
    ref = ref.key_rows_by(locus=hl.locus("chr1", 1))
    ref = ref.key_cols_by(s=hl.str(ref.col_idx))
    ref = ref.annotate_entries(LEN=1000, GQ=40, MIN_GQ=35, MIN_DP=12)
    ref = ref.select_rows().select_cols().select_globals()
    return hl.vds.VariantDataset(ref, var)


def options(**overrides) -> object:
    values = {
        "n_workers": 1,
        "cores_per_worker": 1,
        "memory_gb_per_core": 14.0,
        "target_partition_mib": None,
        "partitions_per_core": 1.0,
        "sample_windows": 4,
        "window_chunks": 8,
        "ref_block_padding": 100_000,
        "output_json": None,
    }
    values.update(overrides)
    return estimator.EstimateOptions(**values)


class UnitTests(unittest.TestCase):
    def test_estimator_defaults_match_cluster(self) -> None:
        config, opts = estimator.parse_args(["input.vds"])
        self.assertEqual((opts.n_workers, opts.cores_per_worker, opts.memory_gb_per_core), (30, 4, 14.0))
        self.assertEqual(estimator.target_partition_mib(opts), 224.0)
        self.assertEqual(config.max_alleles, 10)
        self.assertEqual(config.n_partitions, 0)

    def test_estimator_passes_pipeline_options(self) -> None:
        config, _ = estimator.parse_args(["input.vds", "--max-alleles", "2", "--annotations", "AD", "--keep-gvcf-info"])
        self.assertEqual(config.max_alleles, 2)
        self.assertEqual(config.annotations, ("AD",))
        self.assertTrue(config.strict_annotations)
        self.assertFalse(config.drop_gvcf_info)

    def test_invalid_arguments(self) -> None:
        for argv in (["input.vds", "--n-workers", "0"], ["input.vds", "--memory-gb-per-core", "0"]):
            with self.subTest(argv=argv), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                estimator.parse_args(argv)

    def test_vds_to_mt_n_partitions_option(self) -> None:
        self.assertEqual(vds_to_mt.parse_args(["in.vds", "out.mt"]).n_partitions, 0)
        self.assertEqual(vds_to_mt.parse_args(["in.vds", "out.mt", "--n-partitions", "50"]).n_partitions, 50)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            vds_to_mt.parse_args(["in.vds", "out.mt", "--n-partitions", "-1"])

    def test_type_bytes(self) -> None:
        self.assertEqual(estimator.estimate_type_bytes(hl.tcall), 4.0)
        self.assertEqual(estimator.estimate_type_bytes(hl.tarray(hl.tint32), mean_length=2.0), 16.0)
        self.assertEqual(estimator.estimate_type_bytes(hl.tstruct(a=hl.tint32, b=hl.tfloat64)), 13.0)

    def test_recommend_size_and_core_bounds(self) -> None:
        field = estimator.FieldStats("int32", 1.0, None, 99.0)  # 100 bytes per entry with the struct allowance
        sample = estimator.SampleStats(variant_rows=100, dense_rows=50, entry_fields={"X": field}, row_bytes=0.0)
        # 2,000,000 rows kept x 1000 samples x 100 bytes x 1.25 overhead = ~233 GiB.
        report = estimator.recommend(
            total_variant_rows=4_000_000, n_cols=1000, current_partitions=50_000, sample=sample, options=options()
        )
        payload = 2_000_000 * 1000 * 100 * estimator.PAYLOAD_OVERHEAD_FACTOR
        expected = -(-payload // (224 * estimator._MIB))
        self.assertEqual(report["dimensions"]["estimated_output_rows"], 2_000_000)
        self.assertEqual(report["partitions"]["recommended"], expected)
        self.assertEqual(report["action"], "decrease")

        # A tiny dataset on a large cluster is driven by cores, capped by rows.
        report = estimator.recommend(
            total_variant_rows=1000,
            n_cols=1,
            current_partitions=10,
            sample=sample,
            options=options(n_workers=30, cores_per_worker=4, partitions_per_core=3.0),
        )
        self.assertEqual(report["partitions"]["recommended"], 360)
        self.assertEqual(report["action"], "increase")


class HailTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.workspace = tempfile.TemporaryDirectory(prefix="vds-estimate-tests-")
        cls.root = Path(cls.workspace.name)
        hl.init(master="local[2]", quiet=True, log=str(cls.root / "hail.log"), tmp_dir=str(cls.root / "tmp"))
        hl.default_reference("GRCh38")
        cls.vds_path = str(cls.root / "input.vds")
        build_vds().write(cls.vds_path)
        cls.vds_rbml_path = str(cls.root / "input_rbml.vds")
        build_vds().write(cls.vds_rbml_path)
        hl.vds.store_ref_block_max_length(cls.vds_rbml_path)

    @classmethod
    def tearDownClass(cls) -> None:
        hl.stop()
        cls.workspace.cleanup()

    def expected_kept_rows(self, max_alleles: int) -> int:
        return sum(1 for i in range(N_VARIANTS) if i % 4 != 0 and (max_alleles >= 3 or i % 5 != 0))

    def test_whole_vds_sample_matches_vds_to_mt(self) -> None:
        # With as many windows as chunks the sample is the whole VDS, so the counts are exact.
        for path in (self.vds_path, self.vds_rbml_path):
            with self.subTest(path=path):
                config, _ = estimator.parse_args([path, "--max-alleles", "2"])
                opts = options(sample_windows=1000, window_chunks=1000)
                report = estimator.estimate(config, opts)
                self.assertEqual(report["dimensions"]["vds_variant_rows"], N_VARIANTS)
                self.assertEqual(report["sample"]["variant_rows"], N_VARIANTS)
                self.assertEqual(report["dimensions"]["estimated_output_rows"], self.expected_kept_rows(2))
                # The reference data join adds a partition to the 8 of variant_data.
                self.assertEqual(report["partitions"]["current"], 9)
                fields = report["entry_fields"]
                self.assertNotIn("LA", fields)
                self.assertEqual(fields["GT"]["defined_fraction"], 1.0)
                # Biallelic sites only: AD has 2 values, PL 3 (reference blocks are filled by default).
                self.assertEqual(fields["AD"]["mean_length"], 2.0)
                self.assertEqual(fields["PL"]["mean_length"], 3.0)

    def test_partial_sample(self) -> None:
        config, _ = estimator.parse_args([self.vds_rbml_path])
        report = estimator.estimate(config, options(sample_windows=2, window_chunks=8))
        self.assertLess(report["sample"]["variant_rows"], N_VARIANTS)
        self.assertGreater(report["sample"]["rows"], 0)

    def test_main_writes_json(self) -> None:
        output = self.root / "report.json"
        with mock.patch.object(vds_to_mt, "init_hail"), contextlib.redirect_stdout(io.StringIO()) as stdout:
            estimator.main([self.vds_rbml_path, "--n-workers", "1", "--cores-per-worker", "1",
                            "--output-json", str(output)])  # fmt: skip
        self.assertIn("Recommended:", stdout.getvalue())
        self.assertEqual(json.loads(output.read_text())["dimensions"]["samples"], N_SAMPLES)

    def test_vds_to_mt_n_partitions(self) -> None:
        for n_partitions, expected in ((0, 9), (3, 3), (12, 12)):
            with self.subTest(n_partitions=n_partitions):
                output = self.root / f"out-{n_partitions}.mt"
                config = vds_to_mt.parse_args([self.vds_path, str(output), "--n-partitions", str(n_partitions)])
                vds_to_mt.write_matrix_table(config)
                mt = hl.read_matrix_table(str(output))
                self.assertEqual(mt.n_partitions(), expected)
                self.assertEqual(mt.count_rows(), self.expected_kept_rows(10))


if __name__ == "__main__":
    unittest.main()
