
#!/usr/bin/env python3

import argparse
import re
import os
import sys


def read_fastq(handle):
    """Read one FASTQ record at a time."""
    while True:
        header = handle.readline()
        if not header:
            return

        seq = handle.readline()
        plus = handle.readline()
        qual = handle.readline()

        if not qual:
            raise RuntimeError("Incomplete FASTQ record.")

        yield header, seq, plus, qual


def normalize_id(header):
    """Remove @ and /1 or /2 from FASTQ read ID."""
    rid = header.strip().split()[0].lstrip("@")
    return re.sub(r"/[12]$", "", rid)


def add_taxid(header, taxid):
    """Append Kraken2 TaxID to FASTQ header."""
    header = header.rstrip("\r\n")

    header = re.sub(
        r"\s+kraken:taxid\|\d+$", "", header
    )

    return f"{header} kraken:taxid|{taxid}\n"


def main():

    parser = argparse.ArgumentParser(
        description="Streaming TaxID annotation for paired FASTQ"
    )

    parser.add_argument("--kraken_output", required=True)
    parser.add_argument("--fq1", required=True)
    parser.add_argument("--fq2", required=True)
    parser.add_argument("--out1", required=True)
    parser.add_argument("--out2", required=True)

    args = parser.parse_args()

    temp1 = args.out1 + ".tmp"
    temp2 = args.out2 + ".tmp"

    count = 0

    print("Starting streaming TaxID annotation...")

    try:
        with open(args.kraken_output, "r") as kraken, \
             open(args.fq1, "r") as f1, \
             open(args.fq2, "r") as f2, \
             open(temp1, "w") as o1, \
             open(temp2, "w") as o2:

            reads1 = iter(read_fastq(f1))
            reads2 = iter(read_fastq(f2))

            for line_number, line in enumerate(kraken, 1):

                fields = line.rstrip("\r\n").split("\t")

                if len(fields) < 3:
                    raise RuntimeError(
                        f"Invalid Kraken output at line {line_number}"
                    )

                status = fields[0]

                # Unclassified reads are absent from classified-out FASTQ.
                if status != "C":
                    continue

                match = re.search(
                    r"\(taxid\s+(\d+)\)",
                    fields[2]
                )

                if not match:
                    raise RuntimeError(
                        f"Cannot extract TaxID at line {line_number}: "
                        f"{fields[2]}"
                    )

                taxid = match.group(1)
                read_id = fields[1]

                try:
                    r1 = next(reads1)
                    r2 = next(reads2)
                except StopIteration:
                    raise RuntimeError(
                        "Classified FASTQ ended before Kraken output."
                    )

                id1 = normalize_id(r1[0])
                id2 = normalize_id(r2[0])

                # Verify read-pair correspondence.
                if id1 != read_id or id2 != read_id:
                    raise RuntimeError(
                        f"Read ID mismatch at Kraken line {line_number}\n"
                        f"Kraken ID: {read_id}\n"
                        f"R1 ID: {id1}\n"
                        f"R2 ID: {id2}\n"
                        "Do not use these outputs until ordering is verified."
                    )

                o1.write(add_taxid(r1[0], taxid))
                o1.write(r1[1])
                o1.write(r1[2])
                o1.write(r1[3])

                o2.write(add_taxid(r2[0], taxid))
                o2.write(r2[1])
                o2.write(r2[2])
                o2.write(r2[3])

                count += 1

                if count % 1000000 == 0:
                    print(
                        f"Processed {count:,} classified read pairs",
                        flush=True
                    )

            # Check that all classified FASTQ records were consumed.
            if next(reads1, None) is not None:
                raise RuntimeError(
                    "Extra records remain in R1 classified FASTQ."
                )

            if next(reads2, None) is not None:
                raise RuntimeError(
                    "Extra records remain in R2 classified FASTQ."
                )

        os.replace(temp1, args.out1)
        os.replace(temp2, args.out2)

        print("\nFinished successfully.")
        print(f"Classified read pairs: {count:,}")
        print(f"R1 output: {args.out1}")
        print(f"R2 output: {args.out2}")

    except Exception:
        for path in (temp1, temp2):
            if os.path.exists(path):
                os.remove(path)
        raise


if __name__ == "__main__":
    main()
