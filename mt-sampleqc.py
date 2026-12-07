#!/usr/bin/env python3
"""Save per-sample MatrixTable QC statistics and an offline histogram report."""

from __future__ import annotations

import argparse
import logging
import os
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlparse

import hail as hl
import numpy as np
import pandas as pd
from bokeh.embed import file_html
from bokeh.layouts import gridplot
from bokeh.models import BasicTicker, ColumnDataSource, DataRange1d, Label, UIElement
from bokeh.plotting import figure
from bokeh.resources import INLINE

LOGGER = logging.getLogger("mt-sampleqc")
METRICS = ("n_snp", "n_indel", "mean_gq", "n_called", "n_not_called", "r_ti_tv", "r_het_hom_var")
OUTPUT_FILES = ("sample_qc.tsv", "sample_qc_histograms.html")


@dataclass(slots=True, frozen=True)
class Config:
    input_mt: str
    output_dir: Path
    bins: int
    tmp_dir: str
    spark_memory: str
    overwrite: bool


def hail_path(path: str) -> str:
    return path if urlparse(path).scheme else Path(path).resolve().as_uri()


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return parsed


def parse_args(argv: Sequence[str] | None = None) -> Config:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_mt", help="Input Hail MatrixTable path or URI.")
    parser.add_argument("output_dir", help="Local directory for the QC table and histogram report.")
    parser.add_argument("--bins", type=positive_int, default=50, help="Histogram bin count. Default: 50.")
    parser.add_argument(
        "--tmp-dir", default="hail-tmp", help="Hail temporary directory path or URI. Default: hail-tmp."
    )
    parser.add_argument("-M", "--spark-memory", default="", help="Optional Spark driver/executor memory, e.g. 16g.")
    parser.add_argument("--overwrite", action="store_true", help="Replace this script's existing output files.")
    args = parser.parse_args(argv)
    if urlparse(args.output_dir).scheme:
        parser.error("output_dir must be a local directory path, not a URI")
    return Config(args.input_mt, Path(args.output_dir), args.bins, args.tmp_dir, args.spark_memory, args.overwrite)


def validate_output_paths(config: Config) -> None:
    if config.output_dir.exists() and not config.output_dir.is_dir():
        raise NotADirectoryError(f"Output directory is not a directory: {config.output_dir}")
    for name in OUTPUT_FILES:
        path = config.output_dir / name
        if path.is_symlink():
            raise ValueError(f"Output must not be a symbolic link: {path}")
        if path.exists():
            if not path.is_file():
                raise IsADirectoryError(f"Output file path is not a file: {path}")
            if not config.overwrite:
                raise FileExistsError(f"Output already exists, use --overwrite to replace it: {path}")


def validate_paths(config: Config) -> None:
    if not urlparse(config.input_mt).scheme and not Path(config.input_mt).exists():
        raise FileNotFoundError(f"Input MatrixTable does not exist: {config.input_mt}")
    validate_output_paths(config)


def init_hail(config: Config) -> None:
    if config.spark_memory:
        os.environ["PYSPARK_SUBMIT_ARGS"] = (
            f"--driver-memory {config.spark_memory} --executor-memory {config.spark_memory} pyspark-shell"
        )
    hl.init(tmp_dir=hail_path(config.tmp_dir))


def validate_matrix_table(mt: hl.MatrixTable) -> None:
    if (
        list(mt.row_key) != ["locus", "alleles"]
        or not isinstance(mt.locus.dtype, hl.tlocus)
        or mt.alleles.dtype != hl.tarray(hl.tstr)
    ):
        raise ValueError("MatrixTable row key must be locus (locus type) and alleles (array<string>).")
    if list(mt.col_key) != ["s"] or mt.s.dtype != hl.tstr:
        raise ValueError("MatrixTable must have a single string column key named 's'.")
    if "GT" not in mt.entry or mt.GT.dtype != hl.tcall:
        raise ValueError("MatrixTable requires a GT entry field of Hail call type.")
    if "GQ" not in mt.entry or mt.GQ.dtype not in (hl.tint32, hl.tint64, hl.tfloat32, hl.tfloat64):
        raise ValueError("MatrixTable requires a numeric GQ entry field.")


def calculate_sample_qc(mt: hl.MatrixTable) -> pd.DataFrame:
    validate_matrix_table(mt)
    n_rows, n_samples = mt.count()
    if n_rows == 0 or n_samples == 0:
        raise ValueError("MatrixTable must contain at least one variant row and one sample.")
    identity = mt.aggregate_cols(
        hl.struct(
            n_missing=hl.agg.count_where(hl.is_missing(mt.s)),
            n_unique=hl.len(hl.agg.collect_as_set(mt.s)),
        )
    )
    if identity.n_missing or identity.n_unique != n_samples:
        raise ValueError("Sample IDs must be defined and unique.")
    LOGGER.info("Computing QC for %s samples across %s variant rows", n_samples, n_rows)

    # mt = mt.select_rows().select_cols().select_globals().select_entries("GT", "GQ")
    # integer_gq = mt.GQ.dtype == hl.tint32
    # if not integer_gq:
    #     # Hail's sample_qc only builds gq_stats for int32 GQ; preserve other numeric types.
    #     mt = mt.annotate_cols(_mean_gq=hl.agg.mean(mt.GQ))
    mt = hl.sample_qc(mt)
    qc = mt.sample_qc
    mt = mt.select_cols(
        n_snp=qc.n_snp,
        n_indel=qc.n_insertion + qc.n_deletion,
        mean_gq=qc.gq_stats.mean,  # if integer_gq else mt._mean_gq,
        n_called=qc.n_called,
        # Hail distinguishes missing GTs from filtered entries; include both in the uncalled total.
        n_not_called=qc.n_not_called + qc.n_filtered,
        r_ti_tv=qc.r_ti_tv,
        r_het_hom_var=qc.r_het_hom_var,
    )
    frame = mt.cols().to_pandas()
    return frame.loc[:, ["s", *METRICS]].sort_values("s").reset_index(drop=True)


def make_histogram(values: Sequence[float] | pd.Series, metric: str, bins: int) -> figure:
    numbers = np.asarray(values, dtype=np.float64)
    finite = numbers[np.isfinite(numbers)]
    excluded = len(numbers) - len(finite)
    if np.isinf(numbers).any():
        LOGGER.warning("%s contains %s infinite value(s), excluded from its histogram", metric, np.isinf(numbers).sum())
    plot = figure(
        title=f"{metric}: {len(finite)} plotted; {excluded} missing/undefined",
        x_axis_label=metric,
        y_axis_label="Number of samples",
        y_range=DataRange1d(start=0),
        width=600,
        height=360,
        tools="pan,wheel_zoom,box_zoom,reset,save",
        tooltips=[("Range", "@left - @right"), ("Samples", "@top")],
    )
    plot.yaxis.ticker = BasicTicker(desired_num_ticks=6, mantissas=[1, 2, 5], min_interval=1)
    if len(finite) == 0:
        plot.add_layout(Label(x=30, y=150, x_units="screen", y_units="screen", text="No defined values"))
        return plot
    counts, edges = np.histogram(finite, bins=bins)
    source = ColumnDataSource(data={"top": counts, "left": edges[:-1], "right": edges[1:]})
    plot.quad(top="top", bottom=0, left="left", right="right", source=source, fill_alpha=0.7, line_color="white")
    return plot


def write_outputs(frame: pd.DataFrame, config: Config) -> None:
    validate_output_paths(config)
    frame = frame.loc[:, ["s", *METRICS]].sort_values("s")
    plots: list[UIElement | None] = [make_histogram(frame[metric], metric, config.bins) for metric in METRICS]
    report = file_html(gridplot(plots, ncols=2), INLINE, title="Per-sample MatrixTable QC")
    table = frame.to_csv(sep="\t", index=False, na_rep="NA")
    config.output_dir.mkdir(parents=True, exist_ok=True)
    (config.output_dir / OUTPUT_FILES[0]).write_text(table, encoding="utf-8")
    (config.output_dir / OUTPUT_FILES[1]).write_text(report, encoding="utf-8")
    for name in OUTPUT_FILES:
        LOGGER.info("Saved %s", config.output_dir / name)


def main(argv: Sequence[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    config = parse_args(argv)
    initialized = False
    try:
        validate_paths(config)
        init_hail(config)
        initialized = True
        frame = calculate_sample_qc(hl.read_matrix_table(hail_path(config.input_mt)))
        write_outputs(frame, config)
    except Exception as error:
        LOGGER.error("Sample QC failed: %s", error)
        return 1
    finally:
        if initialized:
            hl.stop()
    return 0


if __name__ == "__main__":
    sys.exit(main())
