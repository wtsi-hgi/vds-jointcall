import math
import hail as hl

from wxs_qc.config import get_config
from wxs_qc.hail_utils import path_spark
from wxs_qc import hail_utils

_MIB = 1024**2
_GIB = 1024**3


def _estimate_hail_type_bytes(
    t,
    *,
    mean_length=None,
    default_array_length=3.0,
    default_string_bytes=16.0,
):
    """
    Very rough estimate of the logical payload of one defined Hail value.

    This is NOT Hail's encoded/on-disk size.
    It is only intended for partition-size heuristics.
    """

    # Fixed-width primitive types
    if t == hl.tbool:
        return 1.0

    if t == hl.tint32 or t == hl.tfloat32 or t == hl.tcall:
        return 4.0

    if t == hl.tint64 or t == hl.tfloat64:
        return 8.0

    if t == hl.tstr:
        return default_string_bytes

    # A locus is roughly two integer-like pieces of information for our
    # purposes. Exact physical representation is irrelevant here.
    if isinstance(t, hl.tlocus):
        return 8.0

    # Arrays such as AD, PL, LA, GP...
    if isinstance(t, hl.tarray):
        n = default_array_length if mean_length is None else mean_length

        # Small allowance for length / container metadata.
        return 8.0 + n * _estimate_hail_type_bytes(
            t.element_type,
            default_array_length=default_array_length,
            default_string_bytes=default_string_bytes,
        )

    if isinstance(t, hl.tset):
        n = default_array_length if mean_length is None else mean_length
        return 8.0 + n * _estimate_hail_type_bytes(
            t.element_type,
            default_array_length=default_array_length,
            default_string_bytes=default_string_bytes,
        )

    if isinstance(t, hl.tdict):
        n = default_array_length if mean_length is None else mean_length
        pair_bytes = _estimate_hail_type_bytes(t.key_type) + _estimate_hail_type_bytes(t.value_type)
        return 8.0 + n * pair_bytes

    if isinstance(t, hl.tstruct):
        return 1.0 + sum(_estimate_hail_type_bytes(field_type) for _, field_type in t.items())

    # Unknown/rare type: deliberately conservative fallback.
    return 16.0


def _sample_entry_schema(mt, sample_rows):
    """
    Sample the first `sample_rows` MatrixTable rows.

    For each entry field estimate:
      * fraction of values that are defined
      * mean length for arrays/sets

    Sampling avoids scanning the full entries matrix.
    """
    if sample_rows <= 0 or len(mt.entry.dtype) == 0:
        return {}

    sample_mt = mt.head(sample_rows, None)

    exprs = {}

    for field_name, field_type in mt.entry.dtype.items():
        expr = sample_mt.entry[field_name]

        stats = {"defined_fraction": hl.agg.fraction(hl.is_defined(expr))}

        if isinstance(field_type, (hl.tarray, hl.tset)):
            stats["mean_length"] = hl.agg.filter(
                hl.is_defined(expr),
                hl.agg.mean(hl.float64(hl.len(expr))),
            )

        exprs[field_name] = hl.struct(**stats)

    result = sample_mt.aggregate_entries(hl.struct(**exprs))

    return {field_name: result[field_name] for field_name in exprs}


def recommend_mt_partitions(
    mt,
    *,
    n_workers=None,
    cores_per_worker=None,
    memory_gb_per_core=None,
    # Skip mt.count() if these are already known:
    n_rows=None,
    n_cols=None,
    # Small entry sample. 1000-5000 is normally enough.
    sample_rows=2000,
    # Hail recommends roughly 2-4 partitions/core.
    partitions_per_core=3.0,
    # If None, inferred from RAM/core.
    target_partition_mib=None,
    # Allowance for Hail representation, missingness,
    # container metadata, temporary objects, etc.
    payload_overhead_factor=1.25,
):
    """
    Recommend a MatrixTable partition count.

    Returns a dictionary containing:
      * row / column / entry counts
      * entry schema estimates
      * estimated logical payload
      * current partitions
      * recommended target and range

    Important:
      This is a heuristic, not an exact model of Hail's physical encoding.
    """

    # ------------------------------------------------------------------
    # 1. Basic dimensions
    # ------------------------------------------------------------------

    if n_rows is None or n_cols is None:
        counted_rows, counted_cols = mt.count()

        if n_rows is None:
            n_rows = counted_rows

        if n_cols is None:
            n_cols = counted_cols

    current_partitions = mt.n_partitions()

    n_matrix_entries = n_rows * n_cols

    # ------------------------------------------------------------------
    # 2. Cluster parallelism
    # ------------------------------------------------------------------

    if (n_workers is None) != (cores_per_worker is None):
        raise ValueError("Provide both n_workers and cores_per_worker, or neither.")

    if n_workers is not None:
        total_cores = n_workers * cores_per_worker
    else:
        total_cores = None

    # ------------------------------------------------------------------
    # 3. Pick desired logical payload per partition
    # ------------------------------------------------------------------

    if target_partition_mib is None:
        if memory_gb_per_core is None:
            # Good general starting point.
            target_partition_mib = 128.0
        else:
            # Heuristic:
            #
            #   4 GiB/core  -> ~64 MiB
            #   8 GiB/core  -> ~128 MiB
            #   16 GiB/core -> ~256 MiB
            #
            # We deliberately leave most RAM available for decoded data,
            # aggregators, JVM/Spark overhead, joins, etc.
            target_partition_mib = memory_gb_per_core * 1024.0 / 64.0

            target_partition_mib = min(
                256.0,
                max(64.0, target_partition_mib),
            )

    # ------------------------------------------------------------------
    # 4. Sample entry fields
    # ------------------------------------------------------------------

    actual_sample_rows = min(sample_rows, n_rows)

    sample_stats = _sample_entry_schema(
        mt,
        actual_sample_rows,
    )

    field_details = {}

    # Allow ~1 bit / field / entry for missingness metadata.
    missingness_bytes = 1.0 / 8.0

    estimated_entry_bytes = 1.0  # small struct/entry allowance

    for field_name, field_type in mt.entry.dtype.items():
        stats = sample_stats.get(field_name)

        if stats is None:
            defined_fraction = 1.0
            mean_length = None
        else:
            defined_fraction = stats["defined_fraction"]

            if isinstance(field_type, (hl.tarray, hl.tset)):
                mean_length = stats["mean_length"]
            else:
                mean_length = None

        bytes_when_defined = _estimate_hail_type_bytes(
            field_type,
            mean_length=mean_length,
        )

        expected_bytes = defined_fraction * bytes_when_defined + missingness_bytes

        estimated_entry_bytes += expected_bytes

        field_details[field_name] = {
            "type": str(field_type),
            "defined_fraction": defined_fraction,
            "mean_length": mean_length,
            "bytes_when_defined": bytes_when_defined,
            "expected_bytes_per_entry": expected_bytes,
            "estimated_defined_values": int(n_matrix_entries * defined_fraction),
        }

    # ------------------------------------------------------------------
    # 5. Row annotations
    # ------------------------------------------------------------------

    estimated_row_annotation_bytes = _estimate_hail_type_bytes(mt.row.dtype)

    # One MatrixTable row contains:
    #
    #     row annotations
    #       +
    #     n_samples × entry payload
    #
    bytes_per_matrix_row = estimated_row_annotation_bytes + n_cols * estimated_entry_bytes

    estimated_payload_bytes = n_rows * bytes_per_matrix_row * payload_overhead_factor

    # ------------------------------------------------------------------
    # 6. Partition count based on payload size
    # ------------------------------------------------------------------

    target_partition_bytes = target_partition_mib * _MIB

    partitions_from_size = math.ceil(estimated_payload_bytes / target_partition_bytes)

    # ------------------------------------------------------------------
    # 7. Partition count based on available parallelism
    # ------------------------------------------------------------------

    if total_cores is not None:
        partitions_from_cores = math.ceil(total_cores * partitions_per_core)
    else:
        partitions_from_cores = 1

    recommended = max(
        partitions_from_size,
        partitions_from_cores,
    )

    # More partitions than rows are useless.
    recommended = min(recommended, n_rows)

    # ------------------------------------------------------------------
    # 8. Produce a deliberately broad "good" range.
    #
    # Lower bound:
    #   ~2x target partition payload
    #   and at least 2 partitions/core
    #
    # Upper bound:
    #   ~0.5x target partition payload
    #   and at least 4 partitions/core
    # ------------------------------------------------------------------

    lower_from_size = math.ceil(estimated_payload_bytes / (target_partition_bytes * 2.0))

    upper_from_size = math.ceil(estimated_payload_bytes / (target_partition_bytes * 0.5))

    if total_cores is not None:
        lower_from_cores = 2 * total_cores
        upper_from_cores = 4 * total_cores
    else:
        lower_from_cores = 1
        upper_from_cores = 1

    recommended_low = max(
        lower_from_size,
        lower_from_cores,
    )

    recommended_high = max(
        upper_from_size,
        upper_from_cores,
    )

    recommended_low = min(recommended_low, n_rows)
    recommended_high = min(recommended_high, n_rows)

    # ------------------------------------------------------------------
    # 9. Describe what to do
    # ------------------------------------------------------------------

    if current_partitions < recommended_low:
        action = "increase"
        action_detail = "Current partition count is probably too low. " "Increasing requires redistribution/shuffle."

    elif current_partitions > recommended_high:
        action = "decrease"
        action_detail = (
            "Current partition count is probably unnecessarily high. "
            "If existing partitions are reasonably balanced, "
            "coalescing without a shuffle is preferable."
        )

    else:
        action = "keep"
        action_detail = (
            "Current partition count is inside the heuristic good range. "
            "I would benchmark the actual slow operation before repartitioning."
        )

    # ------------------------------------------------------------------
    # 10. Useful derived diagnostics
    # ------------------------------------------------------------------

    rows_per_partition = n_rows / recommended

    entries_per_partition = n_matrix_entries / recommended

    estimated_mib_per_partition = estimated_payload_bytes / recommended / _MIB

    return {
        "dimensions": {
            "rows_variants": n_rows,
            "columns_samples": n_cols,
            "matrix_entries": n_matrix_entries,
        },
        "entry_schema": field_details,
        "estimated_entry_bytes": estimated_entry_bytes,
        "estimated_row_annotation_bytes": estimated_row_annotation_bytes,
        "estimated_matrix_row_bytes": bytes_per_matrix_row,
        "estimated_total_payload_gib": estimated_payload_bytes / _GIB,
        "cluster": {
            "workers": n_workers,
            "cores_per_worker": cores_per_worker,
            "total_cores": total_cores,
            "memory_gb_per_core": memory_gb_per_core,
        },
        "heuristic": {
            "target_partition_mib": target_partition_mib,
            "partitions_per_core": partitions_per_core,
            "partitions_from_size": partitions_from_size,
            "partitions_from_cores": partitions_from_cores,
        },
        "partitions": {
            "current": current_partitions,
            "recommended": recommended,
            "recommended_range": (
                recommended_low,
                recommended_high,
            ),
        },
        "recommended_partition_contents": {
            "rows": rows_per_partition,
            "matrix_entries": entries_per_partition,
            "estimated_payload_mib": estimated_mib_per_partition,
        },
        "action": action,
        "action_detail": action_detail,
    }


def print_partition_report(report):
    d = report["dimensions"]
    p = report["partitions"]
    h = report["heuristic"]
    c = report["recommended_partition_contents"]

    print(f"Rows / variants:      {d['rows_variants']:,}")
    print(f"Columns / samples:    {d['columns_samples']:,}")
    print(f"Matrix entries:       {d['matrix_entries']:,}")

    print()

    print(f"Estimated payload:    " f"{report['estimated_total_payload_gib']:,.1f} GiB")
    print(f"Estimated entry size: " f"{report['estimated_entry_bytes']:.1f} bytes")

    print()

    print(f"Current partitions:   {p['current']:,}")
    print(f"Recommended:          {p['recommended']:,}")
    print(f"Recommended range:    " f"{p['recommended_range'][0]:,} - " f"{p['recommended_range'][1]:,}")

    print()

    print(f"Target MiB/partition: " f"{h['target_partition_mib']:.0f}")
    print(f"Rows/partition:       " f"{c['rows']:,.0f}")
    print(f"Entries/partition:    " f"{c['matrix_entries']:,.0f}")
    print(f"Est. MiB/partition:   " f"{c['estimated_payload_mib']:,.1f}")

    print()

    print(f"Recommendation:       " f"{report['action'].upper()}")
    print(report["action_detail"])

    print("\nEntry fields:")

    for field, info in report["entry_schema"].items():
        extra = ""

        if info["mean_length"] is not None:
            extra = f", mean length " f"{info['mean_length']:.2f}"

        print(f"  {field:12s} " f"{info['type']:20s} " f"defined={info['defined_fraction']:.3f}" f"{extra}")


def main() -> None:
    # = STEP SETUP = #
    config = get_config()

    tmp_dir = config["general"]["tmp_dir"]

    # = STEP PARAMETERS = #

    # = STEP DEPENDENCIES = #
    mtpath = config["stage1"]["gatk_mt_outfile"]

    # = STEP LOGIC = #
    _ = hail_utils.init_hl(tmp_dir)

    mt = hl.read_matrix_table(path_spark(mtpath))

    report = recommend_mt_partitions(
        mt,
        n_workers=30,
        cores_per_worker=4,
        memory_gb_per_core=16,
    )
    print_partition_report(report)


if __name__ == "__main__":
    main()
