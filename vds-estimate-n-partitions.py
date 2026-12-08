#!/usr/bin/env python3
"""Roughly estimate the number of partitions for the dense MatrixTable that vds-to-mt.py builds from a VDS.

The estimate only uses VDS metadata and the output schema of the vds-to-mt.py pipeline, which is built lazily
and never computed. It assumes every VDS variant site is kept and every entry field is defined, estimates the
in-memory size of an entry from the field types, and divides it by a compression ratio to get the on-disk size.
The result is a ballpark value for ``vds-to-mt.py --n-partitions``.

Example:
    python vds-estimate-n-partitions.py input.vds --tmp-dir hail-tmp
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import logging
import math
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import hail as hl

LOGGER = logging.getLogger("vds-estimate-n-partitions")


def load_vds_to_mt() -> Any:
    # vds-to-mt.py is not an importable module name, so it is loaded from its path.
    script = Path(__file__).resolve().parent / "vds-to-mt.py"
    spec = importlib.util.spec_from_file_location("vds_to_mt", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


vds_to_mt = load_vds_to_mt()

_MIB = 1024**2
_GIB = 1024**3
# In-memory to on-disk size. With the default vds-to-mt.py fields (~73 bytes per entry in memory) this gives
# ~4.5 bytes per entry on disk. A rough guess; calibrate it from a written MatrixTable if needed.
DEFAULT_COMPRESSION_RATIO = 32.0
# On-disk size per partition.

DEFAULT_TARGET_PARTITION_MIB = 256.0
# Assumed array lengths at a biallelic site; other arrays use DEFAULT_ARRAY_LENGTH.
ARRAY_LENGTHS = {"AD": 2.0, "PL": 3.0, "SB": 4.0}
DEFAULT_ARRAY_LENGTH = 3.0


@dataclass(slots=True, frozen=True)
class EstimateOptions:
    n_workers: int
    cores_per_worker: int
    target_partition_mib: float
    compression_ratio: float
    partitions_per_core: float
    output_json: str | None


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return parsed


def positive_float(value: str) -> float:
    parsed = float(value)
    if not parsed > 0:
        raise argparse.ArgumentTypeError("must be a positive number")
    return parsed


def estimate_type_bytes(t: hl.HailType, length: float = DEFAULT_ARRAY_LENGTH) -> float:
    """Very rough logical payload of one defined Hail value; not Hail's encoded or on-disk size."""
    if t == hl.tbool:
        return 1.0
    if t in (hl.tint32, hl.tfloat32, hl.tcall):
        return 4.0
    if t in (hl.tint64, hl.tfloat64):
        return 8.0
    if t == hl.tstr:
        return 16.0
    if isinstance(t, hl.tlocus):
        return 8.0
    if isinstance(t, (hl.tarray, hl.tset)):
        return 8.0 + length * estimate_type_bytes(t.element_type)
    if isinstance(t, hl.tdict):
        return 8.0 + length * (estimate_type_bytes(t.key_type) + estimate_type_bytes(t.value_type))
    if isinstance(t, hl.tstruct):
        return 1.0 + sum(
            estimate_type_bytes(field_type, ARRAY_LENGTHS.get(name, DEFAULT_ARRAY_LENGTH))
            for name, field_type in t.items()
        )
    # Unknown or rare type: deliberately conservative.
    return 16.0


def recommend(
    *,
    n_rows: int,
    n_cols: int,
    current_partitions: int,
    entry_type: hl.tstruct,
    row_type: hl.tstruct,
    options: EstimateOptions,
) -> dict[str, Any]:
    field_bytes = {
        name: estimate_type_bytes(field_type, ARRAY_LENGTHS.get(name, DEFAULT_ARRAY_LENGTH))
        for name, field_type in entry_type.items()
    }
    entry_bytes = estimate_type_bytes(entry_type)
    row_bytes = estimate_type_bytes(row_type)
    disk_bytes = n_rows * (row_bytes + n_cols * entry_bytes) / options.compression_ratio

    total_cores = options.n_workers * options.cores_per_worker
    partitions_from_size = math.ceil(disk_bytes / (options.target_partition_mib * _MIB))
    partitions_from_cores = math.ceil(total_cores * options.partitions_per_core)
    # More partitions than rows are useless.
    recommended = max(1, min(max(partitions_from_size, partitions_from_cores), n_rows))

    return {
        "rows": n_rows,
        "samples": n_cols,
        "entry_fields": {name: {"type": str(entry_type[name]), "bytes": b} for name, b in field_bytes.items()},
        "estimated_entry_bytes_in_memory": entry_bytes,
        "estimated_row_bytes_in_memory": row_bytes,
        "compression_ratio": options.compression_ratio,
        "estimated_entry_bytes_on_disk": entry_bytes / options.compression_ratio,
        "estimated_disk_gib": disk_bytes / _GIB,
        "total_cores": total_cores,
        "target_partition_mib": options.target_partition_mib,
        "partitions_from_size": partitions_from_size,
        "partitions_from_cores": partitions_from_cores,
        "current_partitions": current_partitions,
        "recommended_partitions": recommended,
    }


def format_report(report: dict[str, Any]) -> str:
    lines = [
        f"Rows (all VDS sites):    {report['rows']:,}",
        f"Samples:                 {report['samples']:,}",
        f"Entry size in memory:    {report['estimated_entry_bytes_in_memory']:.1f} bytes",
        f"Entry size on disk:      {report['estimated_entry_bytes_on_disk']:.1f} bytes "
        f"(compression ratio {report['compression_ratio']:g})",
        f"Estimated size on disk:  {report['estimated_disk_gib']:,.1f} GiB",
        f"Target MiB/partition:    {report['target_partition_mib']:.0f} (on disk)",
        f"Partitions from size:    {report['partitions_from_size']:,}",
        f"Partitions from cores:   {report['partitions_from_cores']:,} ({report['total_cores']:,} cores)",
        "",
        f"Current partitions:      {report['current_partitions']:,} (VDS variant_data; about the vds-to-mt.py default)",
        f"Recommended partitions:  {report['recommended_partitions']:,}",
        f"Use: vds-to-mt.py ... --n-partitions {report['recommended_partitions']}",
        "",
        "Output entry fields (in-memory size):",
    ]
    for name, field in report["entry_fields"].items():
        lines.append(f"  {name:12s} {field['type']:24s} ~{field['bytes']:.0f} bytes")
    return "\n".join(lines)


def parse_args(argv: Sequence[str] | None = None) -> tuple[Any, EstimateOptions]:
    parser = argparse.ArgumentParser(
        description=(
            "Roughly estimate the --n-partitions value for vds-to-mt.py. Annotation options should match the "
            "planned vds-to-mt.py run, because they change the output entry fields."
        ),
    )
    parser.add_argument("input_vds", help="Input Hail VDS path or URI.")
    vds_to_mt.add_pipeline_arguments(parser)
    parser.add_argument("--n-workers", type=positive_int, default=30, help="Spark workers. Default: 30.")
    parser.add_argument("--cores-per-worker", type=positive_int, default=4, help="Cores per worker. Default: 4.")
    parser.add_argument(
        "--target-partition-mib",
        type=positive_float,
        default=DEFAULT_TARGET_PARTITION_MIB,
        help=f"On-disk size per partition in MiB. Default: {DEFAULT_TARGET_PARTITION_MIB:g}.",
    )
    parser.add_argument(
        "--compression-ratio",
        type=positive_float,
        default=DEFAULT_COMPRESSION_RATIO,
        help=(
            "In-memory to on-disk size ratio of an entry. Calibrate it as (in-memory entry bytes from this report) "
            "/ (written MatrixTable size / (rows x samples)). "
            f"Default: {DEFAULT_COMPRESSION_RATIO:g}."
        ),
    )
    parser.add_argument(
        "--partitions-per-core", type=positive_float, default=3.0, help="Minimum partitions per core. Default: 3."
    )
    parser.add_argument("--output-json", default=None, help="Optional local path to write the report as JSON.")
    args = parser.parse_args(argv)

    # Only the input, Hail setup and annotation fields of the vds-to-mt.py Config are used here.
    config = vds_to_mt.build_config(
        args, output_mt="", count_variants=False, overwrite=False, describe=False, n_partitions=0
    )
    options = EstimateOptions(
        n_workers=args.n_workers,
        cores_per_worker=args.cores_per_worker,
        target_partition_mib=args.target_partition_mib,
        compression_ratio=args.compression_ratio,
        partitions_per_core=args.partitions_per_core,
        output_json=args.output_json,
    )
    return config, options


def estimate(config: Any, options: EstimateOptions) -> dict[str, Any]:
    LOGGER.info("=== Reading VDS: %s", config.input_vds)
    vds = hl.vds.read_vds(vds_to_mt.hail_path(config.input_vds))
    # Fast: row and column counts of a freshly read MatrixTable come from metadata.
    n_rows = vds.variant_data.count_rows()
    n_cols = vds.variant_data.count_cols()
    # mt.n_partitions() on the dense MatrixTable would run the densify scan over the whole VDS. The variant_data
    # count comes from metadata; vds-to-mt.py writes about as many partitions by default (a few more, because
    # the dense partitioning comes from joining variant and reference data).
    vds_partitions = vds.variant_data.n_partitions()
    # Built lazily and never computed: only its schema is used.
    mt = vds_to_mt.dense_mt_from_vds(vds, config, check_sb_format=False)
    entry_type, row_type = mt.entry.dtype, mt.row.dtype
    assert isinstance(entry_type, hl.tstruct) and isinstance(row_type, hl.tstruct)
    return recommend(
        n_rows=n_rows,
        n_cols=n_cols,
        current_partitions=vds_partitions,
        entry_type=entry_type,
        row_type=row_type,
        options=options,
    )


def main(argv: Sequence[str] | None = None) -> int:
    vds_to_mt.configure_logging()
    config, options = parse_args(argv)
    vds_to_mt.validate_input_vds(config.input_vds)
    vds_to_mt.ensure_tmp_dir(config.tmp_dir)
    vds_to_mt.init_hail(config)
    report = estimate(config, options)
    print('\n' + "="*80)
    print(format_report(report))
    print("=" * 80 + "\n")
    if options.output_json is not None:
        Path(options.output_json).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        LOGGER.info("Wrote JSON report: %s", options.output_json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
