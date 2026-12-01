"""CLI entry point — parses args, reads the input table, delegates to pipeline.run, writes outputs."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import polars as pl

from constants import (
    COL_BIN,
    DEFAULT_PARAMS,
    FitParams,
)
from download import labelled, name_variants, read_names
from io_layer import apply_bin_ranks, read_reads_table
from log import log
from output_build import build_aa_curve_frame, build_variant_curve_frame, curve_variants
from pipeline import run
from replicate_combine import ReplicateInputs
from run_quality import write_run_quality
from synonymous import (
    COL_AA,
    COL_MUTATIONS,
    COL_NT,
    COL_PARENT,
    COL_PRODUCTIVE,
    SynonymousInputs,
    nt_aa_variants,
)


def _write_frame(frame: pl.DataFrame, path: str) -> None:
    p = Path(path)
    if p.suffix in (".parquet", ".pq"):
        frame.write_parquet(p)
    else:
        frame.write_csv(p, separator="\t")


_REPLICATE_ONLY = ("out_per_replicate", "out_per_replicate_nt", "out_aa_curve")


def _replicate_inputs(args: argparse.Namespace, parser: argparse.ArgumentParser) -> ReplicateInputs | None:
    if args.replicate_column is None:
        if any(getattr(args, name) is not None for name in _REPLICATE_ONLY):
            parser.error("the replicate outputs need --replicate-column")
        return None
    if not args.out_per_replicate:
        parser.error("--replicate-column needs --out-per-replicate")
    return ReplicateInputs(column=args.replicate_column)


def _read_keys(path: str | None, columns: dict[str, pl.DataType]) -> pl.DataFrame | None:
    """A workflow-built TSV, reduced to `columns`. Keys are read as strings, whatever they look like."""
    if path is None:
        return None
    return pl.read_csv(path, separator="\t", columns=list(columns), schema_overrides=columns)


_SYNONYMOUS_ONLY = (
    "out_per_variant",
    "out_per_nt_variant",
    "out_per_replicate_nt",
    "out_nt_aa_variant",
    "out_curve_variants",
    "out_aa_curve",
    "aa_mutations",
    "aa_parent_links",
    "aa_productive",
    "nt_mutations",
    "nt_parent_links",
    "known_distance_aa",
)


def _synonymous_inputs(args: argparse.Namespace, parser: argparse.ArgumentParser) -> SynonymousInputs | None:
    if args.nt_to_aa is None:
        if any(getattr(args, name) for name in _SYNONYMOUS_ONLY):
            parser.error("the synonymous-mode inputs and outputs need --nt-to-aa")
        return None
    if not args.out_per_variant or not args.out_synonymous_summary:
        parser.error("--nt-to-aa needs --out-per-variant and --out-synonymous-summary")
    if args.aa_parent_links is not None and args.aa_mutations is None:
        parser.error("--aa-parent-links needs --aa-mutations")
    if (args.nt_mutations is None) != (args.out_per_nt_variant is None):
        parser.error("--nt-mutations and --out-per-nt-variant come together")
    if args.nt_parent_links is not None and args.nt_mutations is None:
        parser.error("--nt-parent-links needs --nt-mutations")
    return SynonymousInputs(
        nt_to_aa=_read_keys(args.nt_to_aa, {COL_NT: pl.Utf8, COL_AA: pl.Utf8}),
        aa_mutations=_read_keys(args.aa_mutations, {COL_AA: pl.Utf8, COL_MUTATIONS: pl.Utf8}),
        aa_parent_links=_read_keys(args.aa_parent_links, {COL_AA: pl.Utf8, COL_PARENT: pl.Utf8}),
        aa_productive=_read_keys(args.aa_productive, {COL_AA: pl.Utf8, COL_PRODUCTIVE: pl.Utf8}),
        nt_mutations=_read_keys(args.nt_mutations, {COL_NT: pl.Utf8, COL_MUTATIONS: pl.Utf8}),
        nt_parent_links=_read_keys(args.nt_parent_links, {COL_NT: pl.Utf8, COL_PARENT: pl.Utf8}),
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="fit-curves")
    parser.add_argument("--reads", required=True, help="path to reads table (parquet or tsv)")
    parser.add_argument("--out-per-clonotype", required=True)
    parser.add_argument("--out-mean-bin", required=True)
    parser.add_argument("--out-fitted-mean-bin", required=True)
    parser.add_argument("--out-concentration-value", required=True)
    parser.add_argument(
        "--out-nt-aa-variant",
        default=None,
        help="synonymous mode: TSV [clonotypeKey, aaKey], each nt variant's amino-acid variant",
    )
    parser.add_argument(
        "--out-curve-variants",
        default=None,
        help="synonymous mode: TSV [clonotypeKey, aaKey], the nt variants that drew a fitted curve",
    )
    parser.add_argument(
        "--out-aa-curve",
        default=None,
        help="synonymous mode with replicates: each amino-acid variant's curves, from its nt variants' fits",
    )
    parser.add_argument("--params", default=None, help="path to params JSON (optional)")
    parser.add_argument("--target-antigen", default=None)
    parser.add_argument("--antigen-column-ref", default=None)
    parser.add_argument(
        "--sort-fraction-column",
        default=None,
        help="Column name in reads.tsv carrying sort fraction C_bc/C_c per sample. Absent ⇒ no FACS correction.",
    )
    parser.add_argument(
        "--replicate-column",
        default=None,
        help="Column name in reads.tsv naming each sample's replicate. Absent ⇒ one titration.",
    )
    parser.add_argument("--out-per-replicate", default=None, help="one row per (variant, replicate)")
    parser.add_argument(
        "--out-per-replicate-nt",
        default=None,
        help="synonymous mode with replicates: one row per (nt variant, replicate)",
    )
    parser.add_argument(
        "--out-run-warnings", default=None, help="JSON list of what the run must tell the user; [] when nothing"
    )
    parser.add_argument(
        "--out-run-quality",
        default=None,
        help="prefix of the run-quality files: <prefix>outcomes.tsv, <prefix>failure_reasons.tsv, <prefix>summary.json",
    )
    parser.add_argument(
        "--bin-ranks", default=None, help="JSON {bin value: rank}: the user's bin order, lowest fluorescence first"
    )
    parser.add_argument("--out-fit-reads", default=None, help="TSV [clonotypeKey, fitReads]: the reads each fit used")
    parser.add_argument("--nt-to-aa", default=None, help="TSV [ntKey, aaKey]: the nt -> aa linker")
    parser.add_argument("--aa-mutations", default=None, help="TSV [aaKey, mutationCount]")
    parser.add_argument("--aa-parent-links", default=None, help="TSV [aaKey, parentId]: the aa parent linker")
    parser.add_argument("--out-variant-curve", default=None, help="the variant panel's chart of each fit")
    parser.add_argument("--out-per-variant", default=None, help="one row per amino-acid variant")
    parser.add_argument("--out-synonymous-summary", default=None, help="JSON run summary of the combination")
    parser.add_argument("--aa-productive", default=None, help='TSV [aaKey, productive]: "true" / "false"')
    parser.add_argument("--nt-mutations", default=None, help="TSV [ntKey, mutationCount]")
    parser.add_argument("--nt-parent-links", default=None, help="TSV [ntKey, parentId]: the nt parent linker")
    parser.add_argument("--out-per-nt-variant", default=None, help="the nt-grain synonymous columns")
    parser.add_argument(
        "--variant-names", default=None, help="TSV [key, variantId, sequence]: the abundance's variants, named"
    )
    parser.add_argument("--aa-variant-names", default=None, help="TSV [key, variantId, sequence]: the aa variants")
    parser.add_argument(
        "--known-distance",
        default=None,
        help="TSV [key, distance]: each abundance variant's mutations to its nearest known variant",
    )
    parser.add_argument(
        "--known-distance-aa",
        default=None,
        help="synonymous mode: TSV [key, distance]: each amino-acid variant's mutations to its nearest known variant",
    )
    parser.add_argument(
        "--download-prefix",
        default=None,
        help="also write each variant table as <prefix><file name>, its keys replaced by Variant Id and sequence",
    )
    parser.add_argument(
        "--download-headers",
        default=None,
        help="JSON {file name: {column: header}}: the headers of the download copies",
    )
    args = parser.parse_args(argv)
    replicates = _replicate_inputs(args, parser)
    synonymous = _synonymous_inputs(args, parser)

    log(f"Reading input table: {args.reads}")
    # With an order the bin values are labels, read as text so "01" stays "01".
    reads = read_reads_table(args.reads, text_columns=[COL_BIN] if args.bin_ranks else [])
    log(f"Loaded {reads.height} rows, {len(reads.columns)} columns")
    if args.bin_ranks:
        with open(args.bin_ranks) as f:
            ranks = json.load(f)
        reads = apply_bin_ranks(reads, ranks)
        order = ", ".join(f"{rank} = {value}" for value, rank in sorted(ranks.items(), key=lambda kv: kv[1]))
        log(f"Bin order: {order}")
    params = DEFAULT_PARAMS
    if args.params:
        # FitParams rejects an unknown `equation`. An absent one means a pre-existing project on
        # v2.4.0's fit; see FitParams.
        with open(args.params) as f:
            params = FitParams(**json.load(f))
        log(f"Loaded custom params from {args.params}")

    outputs = run(
        reads,
        params=params,
        target_antigen=args.target_antigen,
        antigen_column_ref=args.antigen_column_ref,
        sort_fraction_col=args.sort_fraction_column,
        replicates=replicates,
        synonymous=synonymous,
        read_depth=args.out_fit_reads is not None,
    )
    log("Writing output frames")
    variant_names = read_names(args.variant_names)
    aa_names = read_names(args.aa_variant_names)
    headers: dict[str, dict[str, str]] = {}
    if args.download_headers is not None:
        with open(args.download_headers) as f:
            headers = json.load(f)

    def write(frame: pl.DataFrame, path: str, *, download: bool = True) -> None:
        _write_frame(frame, path)
        if download and args.download_prefix is not None:
            p = Path(path)
            named = labelled(name_variants(frame, variant_names, aa_names), headers.get(p.name))
            _write_frame(named, str(p.with_name(args.download_prefix + p.name)))

    write(outputs["per_clonotype"], args.out_per_clonotype)
    write(outputs["mean_bin"], args.out_mean_bin)
    write(outputs["fitted_mean_bin"], args.out_fitted_mean_bin)
    write(outputs["concentration_value"], args.out_concentration_value, download=False)
    if args.out_variant_curve is not None:
        variant_curve = build_variant_curve_frame(
            outputs["fitted_mean_bin"],
            outputs["concentration_value"],
            outputs["per_clonotype"],
            outputs.get("per_replicate_nt" if synonymous is not None else "per_replicate"),
        )
        _write_frame(variant_curve, args.out_variant_curve)
    if synonymous is not None and args.out_nt_aa_variant is not None:
        write(nt_aa_variants(synonymous.nt_to_aa), args.out_nt_aa_variant)
    if synonymous is not None and args.out_curve_variants is not None:
        link = nt_aa_variants(synonymous.nt_to_aa)
        _write_frame(curve_variants(link, outputs["fitted_mean_bin"]), args.out_curve_variants)
    if synonymous is not None and args.out_aa_curve is not None:
        aa_curve = build_aa_curve_frame(
            outputs["fitted_mean_bin"],
            nt_aa_variants(synonymous.nt_to_aa),
            outputs["concentration_value"],
            outputs["per_variant"],
            outputs.get("per_replicate"),
        )
        _write_frame(aa_curve, args.out_aa_curve)
    if args.out_per_replicate is not None:
        write(outputs["per_replicate"], args.out_per_replicate)
    if args.out_per_replicate_nt is not None:
        write(outputs["per_replicate_nt"], args.out_per_replicate_nt)
    if synonymous is not None:
        write(outputs["per_variant"], args.out_per_variant)
        if args.out_per_nt_variant is not None:
            write(outputs["per_nt_variant"], args.out_per_nt_variant)
        with open(args.out_synonymous_summary, "w") as f:
            json.dump(outputs["synonymous_summary"], f, sort_keys=True)
    if args.out_run_warnings is not None:
        with open(args.out_run_warnings, "w") as f:
            json.dump(outputs.get("run_warnings", []), f)
    if args.out_fit_reads is not None:
        write(outputs["fit_reads"], args.out_fit_reads)
    if args.out_run_quality is not None:
        write_run_quality(
            outputs,
            args.known_distance,
            args.out_run_quality,
            args.known_distance_aa,
            None if synonymous is None else synonymous.nt_to_aa,
        )
    log("CLI done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
