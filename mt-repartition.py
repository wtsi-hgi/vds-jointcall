#!/usr/bin/env python3
"""Repartition a Hail MatrixTable and save it to a different path.

Example:
    python mt-repartition.py input.mt output.mt 10000
"""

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

LOGGER = logging.getLogger("mt-repartition")


@dataclass(slots=True, frozen=True)
class Config:
    input_mt: str
    output_mt: str
    n_partitions: int
    shuffle: bool
    overwrite: bool
    tmp_dir: str
    spark_memory: str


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
    parser.add_argument("output_mt", help="Output Hail MatrixTable path or URI; must differ from input.")
    parser.add_argument("n_partitions", type=positive_int, help="Required positive number of partitions.")
    parser.add_argument("--shuffle", action="store_true", help="Force a shuffle when reducing partitions.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite an existing output MatrixTable.")
    parser.add_argument(
        "--tmp-dir", default="hail-tmp", help="Hail temporary directory path or URI. Default: hail-tmp."
    )
    parser.add_argument("-M", "--spark-memory", default="", help="Optional Spark driver/executor memory, e.g. 16g.")
    args = parser.parse_args(argv)
    if hail_path(args.input_mt).rstrip("/") == hail_path(args.output_mt).rstrip("/"):
        parser.error("input_mt and output_mt must be different paths")
    return Config(**vars(args))


def init_hail(config: Config) -> None:
    if config.spark_memory:
        os.environ["PYSPARK_SUBMIT_ARGS"] = (
            f"--driver-memory {config.spark_memory} --executor-memory {config.spark_memory} pyspark-shell"
        )
    hl.init(tmp_dir=hail_path(config.tmp_dir))


def repartition_matrix_table(config: Config) -> None:
    mt = hl.read_matrix_table(hail_path(config.input_mt))
    current = mt.n_partitions()
    LOGGER.info("Source partitions: %s; target partitions: %s", current, config.n_partitions)
    if current == config.n_partitions:
        LOGGER.info("Partition count already matches the target; stopping without writing output.")
        return

    shuffle = config.shuffle or config.n_partitions > current
    LOGGER.info("Repartitioning with shuffle=%s", shuffle)
    mt = mt.repartition(config.n_partitions, shuffle=shuffle)
    output = hail_path(config.output_mt)
    mt.write(output, overwrite=config.overwrite)
    actual = hl.read_matrix_table(output).n_partitions()
    LOGGER.info("Saved %s with %s partitions", config.output_mt, actual)


def main(argv: Sequence[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    config = parse_args(argv)
    init_hail(config)
    repartition_matrix_table(config)
    hl.stop()

if __name__ == "__main__":
    sys.exit(main())
