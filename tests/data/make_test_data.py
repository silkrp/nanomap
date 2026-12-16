#!/usr/bin/env python3
"""
Make the small test dataset in tests/data/ (deterministic).

  reference.fa             2 random contigs (chrA 60 kb, chrB 40 kb)
  sample1.fastq.gz         Dorado-like FASTQ: header tags qs, RG, mv, MM, ML, MN
  sample2_run1.fastq.gz    as above (converted to sample2_run1.bam by make_test_data.sh)
  sample2_run2.fastq.gz    second run of sample 2
  genes.gtf                3 multi-exon genes on chrB (for --mode cdna / direct_rna)
  rna.fastq.gz             cDNA-like reads from those transcripts (both strands, no tags)
  host.fa                  "mouse" genome for --host_fasta: contigs named like the reference
                           (chrA, chrB) to test name clashes; host chrA 10-20 kb is a copy of
                           reference chrA 10-20 kb with 5% divergence (a conserved region)
  pdx.fastq.gz             xenograft sample: 100 reference reads + 60 host reads (20 of them
                           from the conserved region), read names say which genome

Reads are reference substrings (either strand) with ~1% substitutions. Some reads start with
an ONT adapter sequence (for fastplong to trim) and some are chimeric (two regions joined),
so they give supplementary alignments. MM/ML describe 5hmC (C+h) and 5mC (C+m) calls on
every C of the read as sequenced; MN is the read length.
"""
import gzip, io, random


def gz_text(path):
    """gzip text writer with a fixed timestamp, so regenerated files are byte-identical"""
    return io.TextIOWrapper(gzip.GzipFile(path, mode="wb", mtime=0))


random.seed(42)
COMP = str.maketrans("ACGT", "TGCA")
ADAPTER = "TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT"  # ONT ligation adapter (LA) top strand


def rc(s):
    return s.translate(COMP)[::-1]


def mutate(s, rate=0.01):
    s = list(s)
    for i in range(len(s)):
        if random.random() < rate:
            s[i] = random.choice("ACGT".replace(s[i], ""))
    return "".join(s)


def mod_tags(seq):
    n = seq.count("C")
    skips = ",".join(["0"] * n)
    ml_h = [random.randint(0, 40) for _ in range(n)]
    # the h + m probabilities of one C must not exceed 1 (255), as in real Dorado calls
    ml_m = [random.randint(150, 255 - h) if random.random() < 0.7 else random.randint(0, 40) for h in ml_h]
    mm = f"MM:Z:C+h?{',' + skips if n else ''};C+m?{',' + skips if n else ''};"
    ml = "ML:B:C," + ",".join(map(str, ml_h + ml_m)) if n else "ML:B:C"
    return [mm, ml, f"MN:i:{len(seq)}"]


ref = {"chrA": "".join(random.choice("ACGT") for _ in range(60000)),
       "chrB": "".join(random.choice("ACGT") for _ in range(40000))}
# genes on chrB: (strand, exons as 0-based half-open intervals); introns get GT..AG splice sites
GENES = {
    "GENE1": ("+", [(1000, 1500), (4000, 4400), (8000, 8800)]),
    "GENE2": ("-", [(12000, 12600), (15000, 15300), (17000, 17200), (20000, 20700)]),
    "GENE3": ("+", [(26000, 26900), (30000, 30500)]),
}
chrB = list(ref["chrB"])
for strand, exons in GENES.values():
    for (_, end), (start, _) in zip(exons, exons[1:]):
        donor, acceptor = ("GT", "AG") if strand == "+" else ("CT", "AC")
        chrB[end:end + 2] = donor
        chrB[start - 2:start] = acceptor
ref["chrB"] = "".join(chrB)

with open("reference.fa", "w") as fh:
    for name, s in ref.items():
        fh.write(f">{name}\n")
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")


def region(min_len, max_len):
    chrom = random.choice(list(ref))
    length = random.randint(min_len, max_len)
    start = random.randint(0, len(ref[chrom]) - length)
    s = ref[chrom][start:start + length]
    return s if random.random() < 0.5 else rc(s)


def write_reads(path, prefix, n, run_id):
    with gz_text(path) as fh:
        for i in range(n):
            if i % 10 == 0:   # chimera -> supplementary alignment
                seq = region(1500, 3000) + region(1500, 3000)
            else:
                seq = region(1000, 6000)
            seq = mutate(seq)
            if i % 3 == 0:    # adapter at the read start
                seq = ADAPTER + seq
            tags = [f"qs:f:{random.uniform(12, 25):.2f}", f"RG:Z:{run_id}_dna_r10.4.1_e8.2_400bps_sup@v5.0.0",
                    "mv:B:c,6," + ",".join(random.choice("01") for _ in range(50))] + mod_tags(seq)
            fh.write(f"@{prefix}_{i:04d}\t" + "\t".join(tags) + "\n")
            fh.write(seq + "\n+\n" + "".join(chr(33 + random.randint(15, 40)) for _ in seq) + "\n")


write_reads("sample1.fastq.gz", "s1read", 300, "run1")
write_reads("sample2_run1.fastq.gz", "s2r1read", 150, "run2")
write_reads("sample2_run2.fastq.gz", "s2r2read", 150, "run3")


with open("genes.gtf", "w") as fh:
    for gene, (strand, exons) in GENES.items():
        attrs = f'gene_id "{gene}"; transcript_id "{gene}.1";'
        fh.write(f"chrB\ttest\ttranscript\t{exons[0][0] + 1}\t{exons[-1][1]}\t.\t{strand}\t.\t{attrs}\n")
        for start, end in exons:
            fh.write(f"chrB\ttest\texon\t{start + 1}\t{end}\t.\t{strand}\t.\t{attrs}\n")

with gz_text("rna.fastq.gz") as fh:
    for i in range(200):
        strand, exons = random.choice(list(GENES.values()))
        tx = "".join(ref["chrB"][a:b] for a, b in exons)
        if strand == "-":
            tx = rc(tx)
        seq = tx[random.randint(0, 150):]           # partial 5' ends, as in real reads
        if random.random() < 0.5:                   # cDNA: either strand
            seq = rc(seq)
        seq = mutate(seq)
        fh.write(f"@rnaread_{i:04d}\n{seq}\n+\n" + "".join(chr(33 + random.randint(15, 40)) for _ in seq) + "\n")


# ---- xenograft (PDX) test data: host genome and a mixed sample ----
host = {"chrA": "".join(random.choice("ACGT") for _ in range(50000)),
        "chrB": "".join(random.choice("ACGT") for _ in range(30000))}
conserved = mutate(ref["chrA"][10000:20000], rate=0.05)
host["chrA"] = host["chrA"][:10000] + conserved + host["chrA"][20000:]
with open("host.fa", "w") as fh:
    for name, seq in host.items():
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")


def host_region(min_len, max_len, conserved_only=False):
    if conserved_only:
        chrom, lo, hi = "chrA", 10000, 20000
    else:
        chrom = random.choice(list(host))
        lo, hi = 0, len(host[chrom])
    length = random.randint(min_len, min(max_len, hi - lo))
    start = random.randint(lo, hi - length)
    s = host[chrom][start:start + length]
    return s if random.random() < 0.5 else rc(s)


with gz_text("pdx.fastq.gz") as fh:
    reads = [("graft", region(1000, 6000)) for _ in range(100)]
    reads += [("host", host_region(1000, 6000)) for _ in range(40)]
    reads += [("hostconserved", host_region(1000, 6000, conserved_only=True)) for _ in range(20)]
    for i, (origin, seq) in enumerate(reads):
        seq = mutate(seq)
        tags = [f"qs:f:{random.uniform(12, 25):.2f}"] + mod_tags(seq)
        fh.write(f"@pdx_{origin}_{i:04d}\t" + "\t".join(tags) + "\n")
        fh.write(seq + "\n+\n" + "".join(chr(33 + random.randint(15, 40)) for _ in seq) + "\n")
