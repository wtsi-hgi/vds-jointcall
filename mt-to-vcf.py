#!/usr/bin/env python3
"""Export selected MatrixTable samples to parallel VCF shards or a single VCF."""

from __future__ import annotations

import argparse
import logging
import os
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote, urlparse

import hail as hl

LOGGER = logging.getLogger("mt-to-vcf")


@dataclass(slots=True, frozen=True)
class Config:
    input_mt: str
    output_path: str
    samples: str | None
    blacklist: str | None
    single_vcf: bool
    reference: str
    tmp_dir: str
    spark_memory: str
    overwrite: bool
    num_partitions: int


def has_uri_scheme(path: str) -> bool:
    return urlparse(path).scheme != ""


def hail_path(path: str) -> str:
    if has_uri_scheme(path):
        return path
    return Path(path).resolve().as_uri()


def local_path(path: str) -> Path | None:
    if has_uri_scheme(path):
        return None
    return Path(path)


def init_hail(config: Config) -> None:
    if config.spark_memory != "":
        os.environ["PYSPARK_SUBMIT_ARGS"] = (
            f"--driver-memory {config.spark_memory} --executor-memory {config.spark_memory} pyspark-shell"
        )
        LOGGER.info("=== PYSPARK_SUBMIT_ARGS=%s", os.environ["PYSPARK_SUBMIT_ARGS"])
    else:
        LOGGER.info("=== Skipping PYSPARK_SUBMIT_ARGS because Spark memory option is empty")

    LOGGER.info("=== Initializing Hail with reference=%s tmp_dir=%s", config.reference, config.tmp_dir)
    hl.init(
        tmp_dir=hail_path(config.tmp_dir),
        spark_conf={"spark.rpc.message.maxSize": "1024", "spark.driver.maxResultSize": "0"},
    )
    hl.default_reference(config.reference)


def validate_paths(config: Config) -> None:
    input_mt = local_path(config.input_mt)
    if input_mt is not None:
        if not input_mt.exists():
            raise FileNotFoundError(f"Input MatrixTable does not exist: {input_mt}")

    output_path = local_path(config.output_path)
    if output_path is not None and output_path.exists() and not config.overwrite:
        raise FileExistsError(f"Output already exists, use --overwrite to replace it: {output_path}")


def read_sample_ids(path: str) -> set[str]:
    with hl.hadoop_open(hail_path(path)) as sample_file:
        return {sample_id for line in sample_file if (sample_id := line.strip())}


def describe_sample_ids(sample_ids: set[str]) -> str:
    preview = ", ".join(repr(sample_id) for sample_id in sorted(sample_ids)[:20])
    suffix = ", ..." if len(sample_ids) > 20 else ""
    return f"{len(sample_ids)} sample(s): {preview}{suffix}"


def select_samples(mt: hl.MatrixTable, config: Config) -> hl.MatrixTable:
    if list(mt.col_key) != ["s"] or mt.s.dtype != hl.tstr:
        raise ValueError("Input MatrixTable must have a single string column key named 's' containing sample IDs.")

    samples = read_sample_ids(config.samples) if config.samples is not None else None
    blacklist = read_sample_ids(config.blacklist) if config.blacklist is not None else set()
    if samples is not None and not samples:
        raise ValueError("The --samples file contains no sample IDs.")

    requested = (samples or set()) | blacklist
    if requested:
        # Collect only IDs mentioned in the lists, not the entire cohort's column keys.
        requested_expr = hl.literal(requested)
        present = mt.aggregate_cols(hl.agg.filter(requested_expr.contains(mt.s), hl.agg.collect_as_set(mt.s)))
        missing_blacklist = blacklist - present
        if missing_blacklist:
            LOGGER.warning("Blacklist IDs not found in MatrixTable: %s", describe_sample_ids(missing_blacklist))
        missing_samples = (samples or set()) - present
        if missing_samples:
            raise ValueError(f"Requested IDs not found in MatrixTable: {describe_sample_ids(missing_samples)}")

    if samples is not None:
        mt = mt.filter_cols(hl.literal(samples).contains(mt.s))
    if blacklist:
        mt = mt.filter_cols(~hl.literal(blacklist).contains(mt.s))

    sample_count = mt.count_cols()
    if sample_count == 0:
        raise ValueError("No samples remain for export after sample selection.")
    LOGGER.info("=== Selected %s samples for export", sample_count)
    return mt

def export_vcf(config: Config) -> None:
    LOGGER.info("=== Reading MatrixTable: %s", config.input_mt)
    mt = hl.read_matrix_table(hail_path(config.input_mt))

    mt = select_samples(mt, config)
    if "gvcf_info" in mt.entry:
        mt = mt.drop("gvcf_info")
    if config.num_partitions > 0:
        mt = mt.naive_coalesce(config.num_partitions)

    output_path = local_path(config.output_path)
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)

    parallel = None if config.single_vcf else "header_per_shard"
    LOGGER.info("=== Exporting %s: %s", "single VCF" if config.single_vcf else "VCF shards", config.output_path)
    hl.export_vcf(mt, hail_path(config.output_path), parallel=parallel)


def configure_logging() -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def parse_args(argv: Sequence[str] | None = None) -> Config:
    parser = argparse.ArgumentParser(
        description="Export all or selected Hail MatrixTable samples to VCF shards (default) or a single VCF.",
    )
    parser.add_argument(
        "input_mt",
        help="Input Hail MatrixTable path or URI.",
    )
    parser.add_argument(
        "output_path",
        help=(
            "Output folder path or URI for BGZF-compressed .vcf.bgz shards "
            "(.bgz is appended to the folder name if needed); "
            "with --single-vcf, the output VCF file path or URI."
        ),
    )
    parser.add_argument(
        "--samples",
        help="File path or URI with one sample ID per line to include. Missing IDs are errors.",
    )
    parser.add_argument(
        "--blacklist",
        help="File path or URI with one sample ID per line to exclude after inclusion. Missing IDs produce warnings.",
    )
    parser.add_argument(
        "--single-vcf",
        action="store_true",
        help="Write one VCF file instead of a folder of VCF shards.",
    )
    parser.add_argument(
        "--reference",
        default="GRCh38",
        help="Hail reference genome. Default: GRCh38.",
    )
    parser.add_argument(
        "--tmp-dir",
        default="hail-tmp",
        help="Hail/Spark temporary directory path or URI. Default: hail-tmp.",
    )
    parser.add_argument(
        "-M",
        "--spark-memory",
        type=str,
        default="",
        help=(
            "Spark driver and executor memory used in PYSPARK_SUBMIT_ARGS. "
            "Use an empty value to skip setting it."
        ),
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite an existing output VCF file or shard folder.",
    )
    parser.add_argument(
        "--num-partitions",
        type=int,
        default=0,
        help="Reduce to at most this many partitions, without increasing the current count. Default: 0 (no change.",
    )
    args = parser.parse_args(argv)
    if args.num_partitions < 0:
        parser.error("--num-partitions must be positive")

    output_path = args.output_path
    if not args.single_vcf:
        # Hail selects shard compression from the output directory's suffix.
        output_path = output_path.rstrip("/")
        if not output_path.endswith(".bgz"):
            output_path += ".bgz"

    return Config(
        input_mt=args.input_mt,
        output_path=output_path,
        samples=args.samples,
        blacklist=args.blacklist,
        single_vcf=args.single_vcf,
        reference=args.reference,
        tmp_dir=args.tmp_dir,
        spark_memory=args.spark_memory,
        overwrite=args.overwrite,
        num_partitions=args.num_partitions,
    )


def main(argv: Sequence[str] | None = None) -> int:
    configure_logging()
    config = parse_args(argv)
    try:
        validate_paths(config)
        init_hail(config)
        export_vcf(config)
        LOGGER.info("VCF export completed successfully: %s", config.output_path)
    except Exception as e:
        LOGGER.error(str(e))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
