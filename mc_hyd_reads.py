
#!/usr/bin/env python3
"""MC-HYD paired-end metagenomic read classification using KaijuX."""

import argparse
import csv
import os
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parent
INDEX = ROOT / "kaiju/kaiju_hydrogenases_20261025.fmi"
MAPPING = ROOT / "kaiju/protein_to_subgroup.tsv"

MATE = re.compile(r"(?<![A-Za-z0-9])R([12])(?![A-Za-z0-9])", re.I)

# Minimum and confirmed KaijuX score thresholds.
# Calibrated for the full-length MC-HYD reference database.
THRESHOLDS = {
    "[Fe]": (80, 100),
    "[FeFe]": (120, 200),
    "[NiFe] 1-3": (80, 100),
    "[NiFe] 4": (90, 120),
}

CONFIDENCE_LEVELS = ("confirmed", "unconfirmed", "rejected")


def confidence_group(family, subgroup):
    if family == "[NiFe]":
        if subgroup.startswith("4"):
            return "[NiFe] 4"

        if subgroup.startswith(("1", "2", "3")):
            return "[NiFe] 1-3"

        raise ValueError(f"Unknown [NiFe] subgroup: {subgroup}")

    if family in ("[Fe]", "[FeFe]"):
        return family

    raise ValueError(f"Unknown hydrogenase family: {family}")


def get_confidence(family, subgroup, score):
    minimum, confirmed = THRESHOLDS[
        confidence_group(family, subgroup)
    ]

    if score >= confirmed:
        return "confirmed"

    if score >= minimum:
        return "unconfirmed"

    return "rejected"


def available_threads():
    allocated = int(os.environ.get("SLURM_CPUS_PER_TASK", "0"))

    if allocated:
        return max(1, allocated - 2)

    cpus = (
        len(os.sched_getaffinity(0))
        if hasattr(os, "sched_getaffinity")
        else (os.cpu_count() or 1)
    )

    return max(1, cpus - 2)


def find_pair(folder):
    pairs = {}

    for path in folder.iterdir():
        if not path.is_file() or not path.name.lower().endswith(".fastq.gz"):
            continue

        matches = list(MATE.finditer(path.name))

        if not matches:
            continue

        if len(matches) != 1:
            raise ValueError(f"Ambiguous mate name: {path.name}")

        match = matches[0]
        key = path.name[:match.start()] + "{mate}" + path.name[match.end():]
        mate = int(match.group(1))

        pairs.setdefault(key, {})

        if mate in pairs[key]:
            raise ValueError(f"Duplicate R{mate} for {key}")

        pairs[key][mate] = path

    if len(pairs) != 1 or set(next(iter(pairs.values()), {})) != {1, 2}:
        raise ValueError(
            f"Expected exactly one R1/R2 FASTQ.gz pair in {folder}"
        )

    pair = next(iter(pairs.values()))

    return pair[1], pair[2]


def load_mapping():
    mapping = {}

    with MAPPING.open() as handle:
        for protein, family, subgroup in csv.reader(handle, delimiter="\t"):
            if protein in mapping:
                raise ValueError(f"Duplicate reference ID: {protein}")

            confidence_group(family, subgroup)
            mapping[protein] = (family, subgroup)

    if not mapping:
        raise ValueError("Empty reference mapping")

    return mapping


def classify(fastq, threads, mapping, hits, log):
    cmd = [
        "kaijux",
        "-f", str(INDEX),
        "-i", str(fastq),
        "-a", "greedy",
        "-e", "3",
        "-z", str(threads)
    ]

    total = 0

    with log.open("w") as err:
        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=err,
            text=True,
            bufsize=1024 * 1024
        )

        try:
            for line in proc.stdout:
                total += 1

                if line.startswith("U\t"):
                    continue

                fields = line.rstrip("\n").split("\t")

                if len(fields) < 4 or fields[0] != "C":
                    raise ValueError(
                        f"Invalid KaijuX output at record {total}"
                    )

                read_id = fields[1]

                if read_id.endswith(("/1", "/2")):
                    read_id = read_id[:-2]

                score = int(fields[2])

                proteins = [
                    protein
                    for protein in fields[3].split(",")
                    if protein
                ]

                if not proteins:
                    raise ValueError(
                        f"Missing reference IDs at record {total}"
                    )

                calls = hits.setdefault(read_id, {})

                for protein in proteins:
                    group = mapping.get(protein)

                    if group is None:
                        raise ValueError(f"Unknown reference: {protein}")

                    if group in calls:
                        previous_score, refs = calls[group]

                        if score > previous_score:
                            calls[group] = (score, {protein})

                        elif score == previous_score:
                            refs.add(protein)

                    else:
                        calls[group] = (score, {protein})

            if proc.wait():
                raise RuntimeError(
                    f"KaijuX failed on {fastq}; see {log}"
                )

        except BaseException:
            if proc.poll() is None:
                proc.kill()

            proc.wait()
            raise

        finally:
            proc.stdout.close()

    return total


def run_sample(name, r1, r2, output, threads, mapping):
    destination = output / name
    destination.mkdir()

    hits = {}

    print(f"{name}: R1", flush=True)

    n1 = classify(
        r1, threads, mapping, hits, destination / "R1.log"
    )

    print(f"{name}: R2", flush=True)

    n2 = classify(
        r2, threads, mapping, hits, destination / "R2.log"
    )

    if n1 != n2:
        raise ValueError(f"{name}: R1/R2 read counts differ")

    if n1 == 0:
        raise ValueError(f"{name}: No input reads")

    counts = {
        confidence: Counter()
        for confidence in CONFIDENCE_LEVELS
    }

    pair_counts = Counter()
    normalization_factor = 1_000_000 / n1

    with (destination / "hydrogenase_reads.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "read_id",
            "family",
            "subgroup",
            "score",
            "protein_ids",
            "confidence"
        ])

        for read_id, calls in hits.items():
            pair_confidence = "rejected"

            for (family, subgroup), (score, refs) in sorted(calls.items()):

                confidence = get_confidence(
                    family, subgroup, score
                )

                writer.writerow([
                    read_id,
                    family,
                    subgroup,
                    score,
                    ",".join(sorted(refs)),
                    confidence
                ])

                counts[confidence][family, subgroup] += 1

                if confidence == "confirmed":
                    pair_confidence = "confirmed"

                elif (
                    confidence == "unconfirmed"
                    and pair_confidence == "rejected"
                ):
                    pair_confidence = "unconfirmed"

            pair_counts[pair_confidence] += 1

    counts["combined"] = (
        counts["confirmed"] + counts["unconfirmed"]
    )

    all_groups = sorted(set(mapping.values()))

    with (destination / "hydrogenase_read_summary.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "family",
            "subgroup",
            "raw_reads",
            "normalized_reads",
            "confirmed_raw_reads",
            "confirmed_normalized_reads",
            "unconfirmed_raw_reads",
            "unconfirmed_normalized_reads",
            "rejected_raw_reads",
            "rejected_normalized_reads"
        ])

        for family, subgroup in all_groups:
            group = (family, subgroup)

            combined = counts["combined"][group]
            confirmed = counts["confirmed"][group]
            unconfirmed = counts["unconfirmed"][group]
            rejected = counts["rejected"][group]

            writer.writerow([
                family,
                subgroup,
                combined,
                f"{combined * normalization_factor:.6f}",
                confirmed,
                f"{confirmed * normalization_factor:.6f}",
                unconfirmed,
                f"{unconfirmed * normalization_factor:.6f}",
                rejected,
                f"{rejected * normalization_factor:.6f}"
            ])

    positive = pair_counts["confirmed"] + pair_counts["unconfirmed"]

    print(
        f"{name}: {n1:,} pairs; "
        f"{pair_counts['confirmed']:,} confirmed; "
        f"{pair_counts['unconfirmed']:,} unconfirmed; "
        f"{pair_counts['rejected']:,} rejected; "
        f"{positive * normalization_factor:.3f} retained RPM",
        flush=True
    )

    return counts, n1, pair_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("input", type=Path)
    parser.add_argument("-o", "--output", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=available_threads())

    args = parser.parse_args()

    if args.threads < 1:
        parser.error("--threads must be positive")

    if not shutil.which("kaijux"):
        parser.error("kaijux not found")

    if not INDEX.is_file() or not MAPPING.is_file():
        parser.error("MC-HYD database files missing")

    if not args.input.is_dir():
        parser.error("Input folder does not exist")

    if args.output.exists():
        parser.error("Output folder already exists")

    mapping = load_mapping()
    groups = sorted(set(mapping.values()))

    fastqs = list(args.input.glob("*.fastq.gz"))

    if fastqs:
        samples = [(args.input.name, *find_pair(args.input))]

    else:
        samples = [
            (folder.name, *find_pair(folder))
            for folder in sorted(args.input.iterdir())
            if folder.is_dir()
            and any(folder.glob("*.fastq.gz"))
        ]

    if not samples:
        parser.error("No paired FASTQ.gz files found")

    args.output.mkdir(parents=True)

    # Record the exact thresholds used in this run.

    with (args.output / "kaijux_thresholds.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "family",
            "subgroup",
            "minimum_score",
            "confirmed_score"
        ])

        for family, subgroup in groups:
            minimum, confirmed = THRESHOLDS[
                confidence_group(family, subgroup)
            ]

            writer.writerow([
                family,
                subgroup,
                minimum,
                confirmed
            ])

    results = {}
    totals = {}

    print(f"Samples: {len(samples)}", flush=True)
    print(f"KaijuX threads: {args.threads}", flush=True)

    for group, (minimum, confirmed) in THRESHOLDS.items():
        print(
            f"{group}: minimum={minimum}, confirmed={confirmed}",
            flush=True
        )

    for name, r1, r2 in samples:
        counts, total, pair_counts = run_sample(
            name, r1, r2, args.output, args.threads, mapping
        )

        results[name] = counts
        totals[name] = (total, pair_counts)

    normalization_factors = {
        name: 1_000_000 / total
        for name, (total, _) in totals.items()
    }

    # Raw and RPM-normalized hydrogenase abundance matrices.
    # Preserve the original filenames for combined assignments.

    for confidence in ("combined", "confirmed", "unconfirmed"):

        suffix = "" if confidence == "combined" else f"_{confidence}"

        for normalized in (False, True):

            abundance = "normalized" if normalized else "raw"

            filename = (
                f"hydrogenase_type_by_sample{suffix}_{abundance}.tsv"
            )

            with (args.output / filename).open(
                "w", newline=""
            ) as handle:

                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["family", "subgroup", *results])

                for family, subgroup in groups:
                    group = (family, subgroup)

                    values = [
                        results[sample][confidence].get(group, 0)
                        for sample in results
                    ]

                    if normalized:
                        values = [
                            f"{count * normalization_factors[sample]:.6f}"
                            for sample, count in zip(results, values)
                        ]

                    writer.writerow([
                        family,
                        subgroup,
                        *values
                    ])

    # Sample-level summary.
    # Each pair is counted once at its highest confidence level.

    with (args.output / "sample_summary.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "sample",
            "read_pairs",
            "hydrogenase_positive_pairs",
            "hydrogenase_positive_pairs_normalized",
            "confirmed_pairs",
            "confirmed_pairs_normalized",
            "unconfirmed_pairs",
            "unconfirmed_pairs_normalized",
            "rejected_pairs",
            "rejected_pairs_normalized",
            "unclassified_pairs"
        ])

        for name, (total, pair_counts) in totals.items():

            confirmed = pair_counts["confirmed"]
            unconfirmed = pair_counts["unconfirmed"]
            rejected = pair_counts["rejected"]

            positive = confirmed + unconfirmed
            unclassified = total - confirmed - unconfirmed - rejected

            factor = normalization_factors[name]

            writer.writerow([
                name,
                total,
                positive,
                f"{positive * factor:.6f}",
                confirmed,
                f"{confirmed * factor:.6f}",
                unconfirmed,
                f"{unconfirmed * factor:.6f}",
                rejected,
                f"{rejected * factor:.6f}",
                unclassified
            ])

    (args.output / "COMPLETED").touch()

    print(
        f"\nMC-HYD annotation completed. "
        f"{len(results)} samples. Results: {args.output}",
        flush=True
    )


if __name__ == "__main__":
    main()
