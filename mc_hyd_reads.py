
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
        raise ValueError(f"Expected exactly one R1/R2 FASTQ.gz pair in {folder}")

    pair = next(iter(pairs.values()))

    return pair[1], pair[2]


def load_mapping():
    mapping = {}

    with MAPPING.open() as handle:
        for protein, family, subgroup in csv.reader(handle, delimiter="\t"):
            if protein in mapping:
                raise ValueError(f"Duplicate reference ID: {protein}")

            mapping[protein] = (family, subgroup)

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

                proteins = fields[3].split(",")
                calls = hits.setdefault(read_id, {})

                for protein in proteins:
                    if not protein:
                        continue

                    group = mapping.get(protein)

                    if group is None:
                        raise ValueError(f"Unknown reference: {protein}")

                    if group in calls:
                        previous_score, refs = calls[group]
                        refs.add(protein)

                        if score > previous_score:
                            calls[group] = (score, refs)

                    else:
                        calls[group] = (score, {protein})

                if not any(proteins):
                    raise ValueError(
                        f"Missing reference IDs at record {total}"
                    )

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

    positive = len(hits)
    counts = Counter()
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
            "protein_ids"
        ])

        for read_id, calls in hits.items():
            for (family, subgroup), (score, refs) in calls.items():
                writer.writerow([
                    read_id,
                    family,
                    subgroup,
                    score,
                    ",".join(sorted(refs))
                ])

                counts[family, subgroup] += 1

    with (destination / "hydrogenase_read_summary.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "family",
            "subgroup",
            "raw_reads",
            "normalized_reads"
        ])

        for (family, subgroup), count in sorted(counts.items()):
            writer.writerow([
                family,
                subgroup,
                count,
                f"{count * normalization_factor:.6f}"
            ])

    print(
        f"{name}: {n1:,} pairs; "
        f"{positive:,} positive; "
        f"{positive * normalization_factor:.3f} RPM",
        flush=True
    )

    return counts, n1, positive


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

    results = {}
    totals = {}

    print(f"Samples: {len(samples)}", flush=True)
    print(f"KaijuX threads: {args.threads}", flush=True)

    for name, r1, r2 in samples:
        counts, total, positive = run_sample(
            name, r1, r2, args.output, args.threads, mapping
        )

        results[name] = counts
        totals[name] = (total, positive)

    normalization_factors = {
        name: 1_000_000 / total
        for name, (total, positive) in totals.items()
    }

    # Raw hydrogenase abundance matrix

    with (args.output / "hydrogenase_type_by_sample_raw.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["family", "subgroup", *results])

        for family, subgroup in groups:
            writer.writerow([
                family,
                subgroup,
                *(results[s].get((family, subgroup), 0) for s in results)
            ])

    # RPM-normalized hydrogenase abundance matrix

    with (args.output / "hydrogenase_type_by_sample_normalized.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["family", "subgroup", *results])

        for family, subgroup in groups:
            writer.writerow([
                family,
                subgroup,
                *(
                    f"{results[s].get((family, subgroup), 0) * normalization_factors[s]:.6f}"
                    for s in results
                )
            ])

    # Sample-level summary

    with (args.output / "sample_summary.tsv").open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "sample",
            "read_pairs",
            "hydrogenase_positive_pairs",
            "hydrogenase_positive_pairs_normalized"
        ])

        for name, (total, positive) in totals.items():
            writer.writerow([
                name,
                total,
                positive,
                f"{positive * normalization_factors[name]:.6f}"
            ])

    (args.output / "COMPLETED").touch()

    print(
        f"\nMC-HYD annotation completed. "
        f"{len(results)} samples. Results: {args.output}",
        flush=True
    )


if __name__ == "__main__":
    main()
