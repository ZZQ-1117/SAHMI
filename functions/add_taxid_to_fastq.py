
#!/usr/bin/env python3

import argparse
import gzip
import re
from pathlib import Path


def open_text(path, mode="rt"):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def normalize_id(header):
    read_id = header.split()[0].lstrip("@>")
    if read_id.endswith("/1") or read_id.endswith("/2"):
        read_id = read_id[:-2]
    return read_id


def read_kraken_output(path):
    """
    Read standard Kraken2 output.
    Expected columns:
    status, read ID, taxid/name, length, k-mer assignments.
    """
    taxid_map = {}
    classified = 0
    unclassified = 0

    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")

            if len(fields) < 3:
                continue

            status, read_id, tax_field = fields[:3]

            if status == "U":
                unclassified += 1
                continue

            if status != "C":
                continue

            # Supports both numeric TaxID and --use-names output.
            match = re.search(r"\(taxid\s+(\d+)\)", tax_field)

            if match:
                taxid = match.group(1)
            elif tax_field.strip().isdigit():
                taxid = tax_field.strip()
            else:
                raise ValueError(
                    f"Cannot parse TaxID from Kraken field: {tax_field}"
                )

            key = normalize_id(read_id)

            if key in taxid_map and taxid_map[key] != taxid:
                raise ValueError(
                    f"Conflicting TaxIDs for read {key}: "
                    f"{taxid_map[key]} vs {taxid}"
                )

            taxid_map[key] = taxid
            classified += 1

    print(f"Classified Kraken records: {classified:,}")
    print(f"Unclassified Kraken records: {unclassified:,}")
    print(f"Unique classified read IDs: {len(taxid_map):,}")

    return taxid_map


def annotate_fastq(input_fq, output_fq, taxid_map, mate):
    total = 0
    matched = 0
    missing = 0

    with open_text(input_fq) as inp, open_text(output_fq, "wt") as out:
        while True:
            header = inp.readline()

            if not header:
                break

            sequence = inp.readline()
            plus = inp.readline()
            quality = inp.readline()

            if not all([sequence, plus, quality]):
                raise ValueError(
                    f"Incomplete FASTQ record in {input_fq}"
                )

            if not header.startswith("@"):
                raise ValueError(
                    f"Invalid FASTQ header: {header.strip()}"
                )

            total += 1
            read_id = normalize_id(header)

            if read_id in taxid_map:
                taxid = taxid_map[read_id]
                new_header = (
                    header.rstrip("\r\n")
                    + f" kraken:taxid|{taxid}\n"
                )
                matched += 1
            else:
                new_header = header
                missing += 1

            out.write(new_header)
            out.write(sequence)
            out.write(plus)
            out.write(quality)

    print(f"\nMate {mate}")
    print(f"Total FASTQ reads: {total:,}")
    print(f"Matched TaxID: {matched:,}")
    print(f"Unmatched: {missing:,}")
    print(f"Output: {output_fq}")

    if total > 0 and matched == 0:
        raise RuntimeError(
            f"No FASTQ reads matched Kraken IDs for mate {mate}"
        )

    return matched, missing


def main():
    parser = argparse.ArgumentParser(
        description="Add Kraken2 TaxID annotations to classified FASTQ headers."
    )

    parser.add_argument("--kraken_output", required=True)
    parser.add_argument("--fq1", required=True)
    parser.add_argument("--fq2", required=True)
    parser.add_argument("--out1", required=True)
    parser.add_argument("--out2", required=True)

    args = parser.parse_args()

    taxid_map = read_kraken_output(args.kraken_output)

    if not taxid_map:
        raise RuntimeError("No classified Kraken records found.")

    annotate_fastq(args.fq1, args.out1, taxid_map, 1)
    annotate_fastq(args.fq2, args.out2, taxid_map, 2)

    print("\nTaxID annotation completed.")


if __name__ == "__main__":
    main()
