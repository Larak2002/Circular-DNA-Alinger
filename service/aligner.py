#!/usr/bin/env python3
"""
Circular DNA Aligner
====================
Rotates circular DNA sequences to a canonical starting point using
anchor-based fuzzy k-mer matching.

The algorithm:
  1. Selects the lexicographically smallest k-mer ("anchor") from the first
     (reference) sequence, treating it as circular.
  2. For every other sequence, slides a k-mer window around the full circular
     sequence and finds the position whose k-mer has the smallest edit distance
     to the anchor.
  3. Rotates each sequence so that best-matching position becomes index 0.

Usage — as a library:
    from aligner import calibrate_genomes
    calibrated = calibrate_genomes([("ref", "ATCG..."), ("seq1", "TCGA...")])

Usage — as a CLI:
    # Align all sequences in a FASTA file (first sequence is used as reference):
    python aligner.py --input sequences.fasta --output calibrated.fasta

    # Choose a specific reference sequence by ID:
    python aligner.py --input sequences.fasta --output calibrated.fasta --reference-id NC_005148.1

    # Align a single query to a reference supplied inline:
    python aligner.py --query CGATCGATCG --reference ATCGATCGAT
"""

import argparse
import sys
from typing import List, Optional, Tuple


# ---------------------------------------------------------------------------
# Core algorithm
# ---------------------------------------------------------------------------

def string_distance(s1: str, s2: str, limit: Optional[int] = None) -> int:
    """
    Compute the Levenshtein (edit) distance between s1 and s2.

    Parameters
    ----------
    s1, s2 : str
        Input strings.
    limit : int, optional
        Early-stopping threshold.  If the minimum possible distance in the
        current row already exceeds `limit`, the function returns limit + 1
        immediately.  This makes the inner loop O(1) amortised when sequences
        are very dissimilar, giving a large speed-up when the caller only needs
        to know *whether* the distance is below a threshold.

    Returns
    -------
    int
        Edit distance, or limit + 1 if the true distance exceeds `limit`.
    """
    if len(s1) < len(s2):
        return string_distance(s2, s1, limit)
    if len(s2) == 0:
        return len(s1)

    previous_row = list(range(len(s2) + 1))

    for i, c1 in enumerate(s1):
        current_row = [i + 1]
        min_in_row = current_row[0]

        for j, c2 in enumerate(s2):
            insertions    = previous_row[j + 1] + 1
            deletions     = current_row[j] + 1
            substitutions = previous_row[j] + (c1 != c2)
            dist = min(insertions, deletions, substitutions)
            current_row.append(dist)
            if dist < min_in_row:
                min_in_row = dist

        if limit is not None and min_in_row > limit:
            return limit + 1

        previous_row = current_row

    return previous_row[-1]


def calibrate_genomes(
    genomes: List[Tuple[str, str]],
) -> List[Tuple[str, str]]:
    """
    Rotate a list of circular DNA sequences to a shared canonical start point.

    The first sequence in the list is used as the **reference**.  All others
    are rotated so that their most anchor-similar k-mer is moved to position 0,
    matching the canonical start of the reference.

    Parameters
    ----------
    genomes : list of (seq_id, sequence) tuples
        Input circular sequences.  The first element is the reference.

    Returns
    -------
    list of (seq_id, rotated_sequence) tuples
        Calibrated sequences in the same order as the input.

    Notes
    -----
    * k is chosen as min(35, shortest_genome_length // 2).  A larger k gives a
      more specific anchor but breaks down at high mutation rates.
    * The anchor is the lexicographically smallest k-mer on the circular
      reference — a deterministic, canonical choice that requires no biological
      annotation.
    * Fuzzy matching uses Levenshtein distance with early stopping, so the
      method degrades gracefully with increasing mutation rate rather than
      failing hard.
    """
    if not genomes:
        return []

    min_genome_len = min(len(seq) for _, seq in genomes)
    k = min(35, max(1, min_genome_len // 2))

    ref_id, ref_seq = genomes[0]
    ref_doubled = ref_seq + ref_seq

    # Canonical anchor: lexicographically smallest k-mer on the circular reference
    anchor = min(ref_doubled[i : i + k] for i in range(len(ref_seq)))

    calibrated = []
    for seq_id, seq in genomes:
        if seq == ref_seq:
            # Reference (or identical copy): find exact anchor position
            start = (seq + seq).find(anchor)
            if start == -1:
                start = 0
        else:
            seq_doubled = seq + seq
            n = len(seq)
            best_idx = 0
            min_dist = int(k * 0.45) + 1   # initial tolerance ~45% of anchor length

            for i in range(n):
                candidate = seq_doubled[i : i + k]
                dist = string_distance(anchor, candidate, limit=min_dist)
                if dist < min_dist:
                    min_dist = dist
                    best_idx = i
                    if min_dist == 0:
                        break   # perfect match — no need to continue

            start = best_idx

        calibrated.append((seq_id, seq[start:] + seq[:start]))

    return calibrated


# ---------------------------------------------------------------------------
# FASTA I/O
# ---------------------------------------------------------------------------

def read_fasta(path: str) -> List[Tuple[str, str]]:
    """
    Parse a FASTA file and return a list of (header, sequence) tuples.
    Multi-line sequences are joined into a single string.
    """
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    parts: List[str] = []

    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts).upper()))
                header = line[1:].strip()
                parts = []
            elif line:
                parts.append(line)

    if header is not None:
        records.append((header, "".join(parts).upper()))

    return records


def write_fasta(sequences: List[Tuple[str, str]], path: str, line_width: int = 60) -> None:
    """
    Write a list of (header, sequence) tuples to a FASTA file.
    Sequences are wrapped at `line_width` characters per line.
    """
    with open(path, "w", encoding="utf-8") as fh:
        for header, seq in sequences:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), line_width):
                fh.write(seq[i : i + line_width] + "\n")


def reorder_reference_first(
    records: List[Tuple[str, str]],
    reference_id: str,
) -> List[Tuple[str, str]]:
    """
    Move the sequence whose header starts with `reference_id` to the front.
    Raises ValueError if no match is found.
    """
    for i, (header, seq) in enumerate(records):
        if header == reference_id or header.startswith(reference_id):
            return [records[i]] + records[:i] + records[i + 1 :]
    raise ValueError(
        f"Reference ID '{reference_id}' not found. "
        f"Available IDs: {[h for h, _ in records]}"
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="aligner",
        description=(
            "Calibrate circular DNA sequences to a common start point.\n"
            "The first sequence in the input file is used as the reference\n"
            "unless --reference-id is specified."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    file_group = p.add_argument_group("File mode (align a FASTA file)")
    file_group.add_argument(
        "--input", "-i",
        metavar="INPUT.fasta",
        help="Input FASTA file containing circular sequences.",
    )
    file_group.add_argument(
        "--output", "-o",
        metavar="OUTPUT.fasta",
        help="Output FASTA file for calibrated sequences.  "
             "Defaults to <input>_calibrated.fasta.",
    )
    file_group.add_argument(
        "--reference-id",
        metavar="SEQ_ID",
        help="Header (or prefix) of the sequence to use as reference. "
             "Defaults to the first sequence in the file.",
    )

    inline_group = p.add_argument_group("Inline mode (single query/reference pair)")
    inline_group.add_argument(
        "--query", "-q",
        metavar="SEQUENCE",
        help="Raw DNA sequence to align.",
    )
    inline_group.add_argument(
        "--reference", "-r",
        metavar="SEQUENCE",
        help="Raw DNA reference sequence.",
    )

    return p


def main(argv: Optional[List[str]] = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)

    # --- Inline mode ---
    if args.query or args.reference:
        if not (args.query and args.reference):
            parser.error("--query and --reference must be used together.")

        genomes = [("reference", args.reference.upper()), ("query", args.query.upper())]
        calibrated = calibrate_genomes(genomes)

        print(f"Reference : {calibrated[0][1]}")
        print(f"Query     : {calibrated[1][1]}")
        return

    # --- File mode ---
    if not args.input:
        parser.print_help()
        sys.exit(0)

    records = read_fasta(args.input)
    if not records:
        sys.exit(f"Error: no sequences found in '{args.input}'")

    if args.reference_id:
        records = reorder_reference_first(records, args.reference_id)

    print(f"Calibrating {len(records)} sequence(s) using '{records[0][0]}' as reference…")
    calibrated = calibrate_genomes(records)

    output_path = args.output
    if output_path is None:
        import os
        base, _ = os.path.splitext(args.input)
        output_path = base + "_calibrated.fasta"

    write_fasta(calibrated, output_path)
    print(f"Calibrated sequences written to '{output_path}'")


if __name__ == "__main__":
    main()
