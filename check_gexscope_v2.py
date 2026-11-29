import gzip
from collections import Counter

r1 = "/mnt/i/human_PBMC_Brucellosis/fastq/control_240707002/Control1_231521_R1.fastq.gz"
bcfile = "/mnt/i/human_PBMC_Brucellosis/matrix/Health/barcodes.tsv.gz"

with gzip.open(bcfile, "rt") as f:
    whitelist = set(x.strip() for x in f)

total = 0
matched_reads = 0
invalid_reads = 0
barcode_counts = Counter()

with gzip.open(r1, "rt") as f:
    while True:
        header = f.readline()
        if not header:
            break

        seq = f.readline().strip()
        f.readline()
        f.readline()

        total += 1

        if len(seq) < 72:
            invalid_reads += 1
            continue

        bc1 = seq[0:9]
        bc2 = seq[25:34]
        bc3 = seq[50:59]

        if "N" in bc1 + bc2 + bc3:
            invalid_reads += 1
            continue

        barcode = f"{bc1}_{bc2}_{bc3}"

        if barcode in whitelist:
            matched_reads += 1
            barcode_counts[barcode] += 1

detected = set(barcode_counts)
missing = whitelist - detected

print("\n===== GEXSCOPE V2 Barcode Validation =====")
print("Total reads:", total)
print("Valid barcode reads:", matched_reads)
print("Read matching rate:",
      round(matched_reads / total * 100, 2), "%")
print("Invalid reads:", invalid_reads)

print("\n===== Barcode Coverage =====")
print("Whitelist barcodes:", len(whitelist))
print("Detected unique barcodes:", len(detected))
print("Barcode coverage:",
      round(len(detected) / len(whitelist) * 100, 2), "%")
print("Missing barcodes:", len(missing))

print("\n===== Top 10 Barcodes =====")
for bc, count in barcode_counts.most_common(10):
    print(bc, count)

with open(
    "/mnt/i/human_PBMC_Brucellosis/SAHMI/missing_barcodes.txt", "w"
) as f:
    for bc in sorted(missing):
        f.write(bc + "\n")

print("\nMissing barcode list saved.")
