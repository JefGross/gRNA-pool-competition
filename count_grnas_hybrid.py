#!/usr/bin/env python3
"""Count pooled-library gRNAs by direct, unambiguous edit-distance search.

The supplied library spacers are searched in every FASTQ read in both orientations.
Exact hits have priority, followed by edit distance 1 and then edit distance 2.
Substitutions, insertions, and deletions are supported.  A read is counted only
when all best-distance hits belong to one gRNA; reads whose best hits contain
more than one gRNA are reported as ambiguous and excluded.

SNR52/scaffold flank support and spacer base quality are recorded for QC but
are deliberately not inclusion filters.  This preserves fragmented positive
reads while keeping the evidence needed to audit them.
"""

import argparse
import csv
import gzip
import statistics
from collections import Counter, defaultdict
from pathlib import Path


OBSERVED_ALPHABET = "ACGTN"
CONDITION_ORDER = ["T0", "YPS", "AA", "Furfural", "HLC30", "YPS_2", "HLC20"]


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_library(path):
    rows = read_tsv(path)
    if not rows:
        raise ValueError("The gRNA library is empty")
    seen_genes = set()
    seen_spacers = set()
    for row in rows:
        gene = row["gene"].strip()
        spacer = row["spacer"].upper()
        if not gene:
            raise ValueError("A gRNA record has an empty gene name")
        if gene in seen_genes:
            raise ValueError("Duplicate gRNA gene name: {}".format(gene))
        if spacer in seen_spacers:
            raise ValueError("Duplicate gRNA spacer: {}".format(spacer))
        if len(spacer) != 20 or any(base not in "ACGT" for base in spacer):
            raise ValueError("Invalid 20-nt spacer for {}: {}".format(gene, spacer))
        row["gene"] = gene
        row["spacer"] = spacer
        seen_genes.add(gene)
        seen_spacers.add(spacer)
    return rows


def read_reference(path):
    parts = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                parts.append(line.strip().upper())
    reference = "".join(parts)
    marker = "N" * 20
    if reference.count(marker) != 1:
        raise ValueError("Reference must contain exactly one N20 spacer")
    start = reference.index(marker)
    return reference[:start], reference[start + 20 :]


def one_edit_neighbors(sequence):
    for position, original in enumerate(sequence):
        for base in OBSERVED_ALPHABET:
            if base != original:
                yield sequence[:position] + base + sequence[position + 1 :]
        yield sequence[:position] + sequence[position + 1 :]
    for position in range(len(sequence) + 1):
        for base in OBSERVED_ALPHABET:
            yield sequence[:position] + base + sequence[position:]


def variants_by_distance(sequence, max_distance=2):
    distances = {sequence: 0}
    frontier = {sequence}
    for distance in range(1, max_distance + 1):
        new_frontier = set()
        for current in frontier:
            new_frontier.update(one_edit_neighbors(current))
        new_frontier.difference_update(distances)
        for variant in new_frontier:
            distances[variant] = distance
        frontier = new_frontier
    grouped = defaultdict(set)
    for variant, distance in distances.items():
        grouped[distance].add(variant)
    return grouped


def build_indices(library, max_distance=2):
    indices = {
        distance: defaultdict(dict) for distance in range(max_distance + 1)
    }
    for record_id, record in enumerate(library):
        oriented = (("forward", record["spacer"]), ("reverse", reverse_complement(record["spacer"])))
        for orientation, spacer in oriented:
            grouped = variants_by_distance(spacer, max_distance=max_distance)
            for distance, variants in grouped.items():
                for variant in variants:
                    target = indices[distance][len(variant)]
                    existing = target.get(variant)
                    candidate = (record_id, orientation)
                    if existing is None:
                        target[variant] = candidate
                    elif existing[0] != record_id:
                        # This should not occur for the present library because
                        # its minimum pairwise edit distance is six.  Retain an
                        # explicit collision marker if a future library changes.
                        if isinstance(existing, tuple) and len(existing) == 2:
                            target[variant] = (existing, candidate)
                        elif candidate not in existing:
                            target[variant] = tuple(existing) + (candidate,)
    return indices


def normalize_index_hit(hit):
    if hit is None:
        return ()
    if len(hit) == 2 and isinstance(hit[0], int):
        return (hit,)
    return tuple(hit)


def scan_distance(sequence, index_for_distance):
    representatives = {}
    hit_counts = Counter()
    for length in sorted(index_for_distance):
        if len(sequence) < length:
            continue
        sequence_index = index_for_distance[length]
        for position in range(len(sequence) - length + 1):
            observed = sequence[position : position + length]
            for record_id, orientation in normalize_index_hit(sequence_index.get(observed)):
                hit_counts[record_id] += 1
                candidate = (position, length, orientation, observed)
                if record_id not in representatives or candidate[:2] < representatives[record_id][:2]:
                    representatives[record_id] = candidate
    return representatives, hit_counts


def assign_read(sequence, indices, max_distance=2):
    for distance in range(max_distance + 1):
        representatives, hit_counts = scan_distance(sequence, indices[distance])
        if not representatives:
            continue
        if len(representatives) > 1:
            return {
                "status": "ambiguous_edit{}".format(distance),
                "edit_distance": distance,
                "candidate_record_ids": sorted(representatives),
                "best_hit_count": sum(hit_counts.values()),
            }
        record_id = next(iter(representatives))
        position, observed_length, orientation, observed = representatives[record_id]
        return {
            "status": "exact" if distance == 0 else "edit{}".format(distance),
            "edit_distance": distance,
            "record_id": record_id,
            "position": position,
            "observed_length": observed_length,
            "orientation": orientation,
            "observed": observed,
            "best_hit_count": hit_counts[record_id],
        }
    return {"status": "no_library_spacer"}


def iter_fastq(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality:
                raise ValueError("Truncated FASTQ record: {}".format(path))
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError("Malformed FASTQ record: {}".format(path))
            sequence = sequence.strip().upper()
            quality = quality.strip()
            if len(sequence) != len(quality):
                raise ValueError("Sequence/quality length mismatch: {}".format(path))
            yield header[1:].split(None, 1)[0], sequence, quality


def sequence_identity(observed, expected):
    if not observed:
        return None
    return sum(a == b for a, b in zip(observed, expected)) / len(observed)


def flank_metrics(
    sequence,
    position,
    observed_length,
    orientation,
    left_reference,
    right_reference,
    flank_size=12,
    minimum_bases=8,
    minimum_identity=0.75,
):
    if orientation == "forward":
        expected_left = left_reference[-flank_size:]
        expected_right = right_reference[:flank_size]
    else:
        expected_left = reverse_complement(right_reference[:flank_size])
        expected_right = reverse_complement(left_reference[-flank_size:])

    observed_left = sequence[max(0, position - flank_size) : position]
    observed_right = sequence[
        position + observed_length : position + observed_length + flank_size
    ]
    expected_left = expected_left[-len(observed_left) :] if observed_left else ""
    expected_right = expected_right[: len(observed_right)]
    left_identity = sequence_identity(observed_left, expected_left)
    right_identity = sequence_identity(observed_right, expected_right)
    left_supported = (
        len(observed_left) >= minimum_bases and left_identity >= minimum_identity
    )
    right_supported = (
        len(observed_right) >= minimum_bases and right_identity >= minimum_identity
    )
    return {
        "left_flank_bases": len(observed_left),
        "left_flank_identity": left_identity,
        "right_flank_bases": len(observed_right),
        "right_flank_identity": right_identity,
        "left_flank_supported": left_supported,
        "right_flank_supported": right_supported,
        "both_flanks_supported": left_supported and right_supported,
        "one_flank_supported": left_supported != right_supported,
        "no_flank_supported": not left_supported and not right_supported,
        "full_12nt_both_sides": len(observed_left) == flank_size
        and len(observed_right) == flank_size,
    }


def mean_phred(quality, position, observed_length):
    segment = quality[position : position + observed_length]
    return sum(ord(char) - 33 for char in segment) / len(segment) if segment else None


def format_value(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        return "{:.6f}".format(value)
    return str(value)


def update_edit_profile(metrics, edit_distance, observed_length, oriented_spacer, observed):
    if edit_distance == 0:
        return
    if edit_distance == 1:
        if observed_length == 19:
            metrics["edit1_deletion_reads"] += 1
        elif observed_length == 21:
            metrics["edit1_insertion_reads"] += 1
        else:
            metrics["edit1_substitution_reads"] += 1
        return
    metrics["edit2_length{}_reads".format(observed_length)] += 1
    if observed_length == 20:
        hamming = sum(a != b for a, b in zip(oriented_spacer, observed))
        if hamming == 2:
            metrics["edit2_two_substitution_reads"] += 1
        else:
            metrics["edit2_complex_length20_reads"] += 1


def count_sample(
    sample,
    fastq_paths,
    library,
    indices,
    left_reference,
    right_reference,
    output_dir,
):
    metrics = Counter()
    counts = {distance: Counter() for distance in range(3)}
    seen = set()
    assignment_path = output_dir / "assignments" / "{}.assignments.tsv.gz".format(sample)
    assignment_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "sample",
        "read_id",
        "status",
        "gene",
        "library_spacer",
        "observed_spacer",
        "observed_length",
        "edit_distance",
        "orientation",
        "position",
        "read_length",
        "mean_spacer_q",
        "best_hit_count",
        "candidate_genes",
        "left_flank_bases",
        "left_flank_identity",
        "right_flank_bases",
        "right_flank_identity",
        "left_flank_supported",
        "right_flank_supported",
        "both_flanks_supported",
        "one_flank_supported",
        "no_flank_supported",
        "full_12nt_both_sides",
    ]
    with gzip.open(assignment_path, "wt", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for fastq_path in fastq_paths:
            for read_id, sequence, quality in iter_fastq(fastq_path):
                if read_id in seen:
                    raise ValueError("Duplicate read ID in {}: {}".format(sample, read_id))
                seen.add(read_id)
                metrics["total_reads"] += 1
                assignment = assign_read(sequence, indices)
                status = assignment["status"]
                row = {
                    "sample": sample,
                    "read_id": read_id,
                    "status": status,
                    "read_length": len(sequence),
                    "best_hit_count": assignment.get("best_hit_count", ""),
                }
                if status.startswith("ambiguous"):
                    distance = assignment["edit_distance"]
                    metrics["ambiguous_edit{}_reads".format(distance)] += 1
                    row["edit_distance"] = distance
                    row["candidate_genes"] = ";".join(
                        library[index]["gene"] for index in assignment["candidate_record_ids"]
                    )
                elif status == "no_library_spacer":
                    metrics["no_library_spacer_reads"] += 1
                else:
                    distance = assignment["edit_distance"]
                    record_id = assignment["record_id"]
                    record = library[record_id]
                    observed_length = assignment["observed_length"]
                    position = assignment["position"]
                    orientation = assignment["orientation"]
                    oriented_spacer = (
                        record["spacer"]
                        if orientation == "forward"
                        else reverse_complement(record["spacer"])
                    )
                    spacer_q = mean_phred(quality, position, observed_length)
                    flanks = flank_metrics(
                        sequence,
                        position,
                        observed_length,
                        orientation,
                        left_reference,
                        right_reference,
                    )
                    counts[distance][record_id] += 1
                    metrics["assigned_{}_reads".format(status)] += 1
                    metrics["assigned_total_reads"] += 1
                    if assignment["best_hit_count"] > 1:
                        metrics["assigned_multiple_best_hits_same_gene"] += 1
                    if spacer_q is not None and spacer_q < 7.0:
                        metrics["assigned_mean_q_lt7_reads"] += 1
                    if flanks["both_flanks_supported"]:
                        metrics["assigned_both_flanks_supported"] += 1
                    elif flanks["one_flank_supported"]:
                        metrics["assigned_one_flank_supported"] += 1
                    else:
                        metrics["assigned_no_flank_supported"] += 1
                    if flanks["full_12nt_both_sides"]:
                        metrics["assigned_full_12nt_both_sides"] += 1
                    update_edit_profile(
                        metrics,
                        distance,
                        observed_length,
                        oriented_spacer,
                        assignment["observed"],
                    )
                    row.update(
                        {
                            "gene": record["gene"],
                            "library_spacer": record["spacer"],
                            "observed_spacer": assignment["observed"],
                            "observed_length": observed_length,
                            "edit_distance": distance,
                            "orientation": orientation,
                            "position": position,
                            "mean_spacer_q": format_value(spacer_q),
                            **{key: format_value(value) for key, value in flanks.items()},
                        }
                    )
                writer.writerow(row)

    metrics["ambiguous_total_reads"] = sum(
        metrics["ambiguous_edit{}_reads".format(distance)] for distance in range(3)
    )
    if metrics["total_reads"] != (
        metrics["assigned_total_reads"]
        + metrics["ambiguous_total_reads"]
        + metrics["no_library_spacer_reads"]
    ):
        raise AssertionError("Read accounting failed for {}".format(sample))

    count_path = output_dir / "counts" / "{}.counts.tsv".format(sample)
    count_path.parent.mkdir(parents=True, exist_ok=True)
    with open(count_path, "w", newline="", encoding="utf-8") as handle:
        count_fields = [
            "gene",
            "spacer",
            "control",
            "exact_count",
            "edit1_count",
            "edit2_count",
            "total_count",
        ]
        writer = csv.DictWriter(
            handle, fieldnames=count_fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for record_id, record in enumerate(library):
            exact = counts[0][record_id]
            edit1 = counts[1][record_id]
            edit2 = counts[2][record_id]
            writer.writerow(
                {
                    "gene": record["gene"],
                    "spacer": record["spacer"],
                    "control": record["control"],
                    "exact_count": exact,
                    "edit1_count": edit1,
                    "edit2_count": edit2,
                    "total_count": exact + edit1 + edit2,
                }
            )

    qc_fields = [
        "sample",
        "total_reads",
        "assigned_exact_reads",
        "assigned_edit1_reads",
        "assigned_edit2_reads",
        "assigned_total_reads",
        "ambiguous_edit0_reads",
        "ambiguous_edit1_reads",
        "ambiguous_edit2_reads",
        "ambiguous_total_reads",
        "no_library_spacer_reads",
        "edit1_substitution_reads",
        "edit1_deletion_reads",
        "edit1_insertion_reads",
        "edit2_length18_reads",
        "edit2_length19_reads",
        "edit2_length20_reads",
        "edit2_length21_reads",
        "edit2_length22_reads",
        "edit2_two_substitution_reads",
        "edit2_complex_length20_reads",
        "assigned_mean_q_lt7_reads",
        "assigned_both_flanks_supported",
        "assigned_one_flank_supported",
        "assigned_no_flank_supported",
        "assigned_full_12nt_both_sides",
        "assigned_multiple_best_hits_same_gene",
        "max_edit_distance",
        "flank_size",
        "minimum_flank_bases_for_support",
        "minimum_flank_identity_for_support",
        "quality_threshold_reported_not_filtered",
    ]
    qc_row = {field: metrics.get(field, 0) for field in qc_fields}
    qc_row.update(
        {
            "sample": sample,
            "max_edit_distance": 2,
            "flank_size": 12,
            "minimum_flank_bases_for_support": 8,
            "minimum_flank_identity_for_support": 0.75,
            "quality_threshold_reported_not_filtered": 7.0,
        }
    )
    qc_path = output_dir / "qc" / "{}.qc.tsv".format(sample)
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    with open(qc_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=qc_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(qc_row)
    return qc_row

