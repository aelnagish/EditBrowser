"""Deep BAM like qian's (~13,700x): reference 300 kb, deep stretch 100-160 kb,
plus 70x elsewhere. 150 bp paired reads, ~1% mismatches, quals, NM/MD/AS tags,
some soft clips, some spliced reads.  python make_deep.py <out> [n_bams] [depth]"""
import sys
from pathlib import Path
import numpy as np, pysam
out = Path(sys.argv[1]); out.mkdir(exist_ok=True)
nb = int(sys.argv[2]) if len(sys.argv) > 2 else 1
depth = int(sys.argv[3]) if len(sys.argv) > 3 else 13700
L = 300_000; RL = 150
rng = np.random.default_rng(11)
seq = rng.choice(np.frombuffer(b"ACGT", np.uint8), L).tobytes()
if not (out / "g.fa").exists():
    with open(out / "g.fa", "w") as fh:
        fh.write(">chr1\n")
        s = seq.decode()
        for i in range(0, L, 60): fh.write(s[i:i+60] + "\n")
    pysam.faidx(str(out / "g.fa"))
    with open(out / "a.gff3", "w") as fh:
        fh.write("##gff-version 3\n")
        for k, p in enumerate(range(5000, L - 5000, 12000)):
            fh.write(f"chr1\t.\tgene\t{p+1}\t{p+3000}\t.\t+\t.\tID=g{k}\n")
            fh.write(f"chr1\t.\tmRNA\t{p+1}\t{p+3000}\t.\t+\t.\tID=g{k}.t1;Parent=g{k}\n")
            for a, b in ((p, p+800), (p+1500, p+3000)):
                fh.write(f"chr1\t.\texon\t{a+1}\t{b}\t.\t+\t.\tParent=g{k}.t1\n")
                fh.write(f"chr1\t.\tCDS\t{a+1}\t{b}\t.\t+\t0\tParent=g{k}.t1\n")
comp = bytes.maketrans(b"ACGT", b"TGCA")
for b in range(1, nb + 1):
    n_deep = depth * 60_000 // RL
    n_bg = 70 * L // RL
    pos = np.concatenate([rng.integers(100_000, 160_000 - RL, n_deep),
                          rng.integers(0, L - RL - 400, n_bg)])
    pos.sort()
    n = len(pos)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}],
           "RG": [{"ID": f"rg{b}", "SM": f"s{b}"}]}
    unsorted = out / f"d{b}.bam"
    kind = rng.random(n)
    mm_pos = rng.integers(0, RL, (n, 3))
    nmm = rng.poisson(1.2, n)
    quals = rng.integers(10, 41, (64, RL)).astype(np.uint8)
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as bam:
        for i in range(n):
            p = int(pos[i]); k = kind[i]
            a = pysam.AlignedSegment(bam.header)
            a.query_name = f"r{b}_{i >> 1}"
            rev = bool(i & 1)
            a.flag = 1 | 2 | (16 if rev else 32) | (128 if rev else 64)
            if k < 0.03:
                a.flag |= 0x400  # duplicate
            a.reference_id = 0; a.reference_start = p; a.mapping_quality = 60 if k > 0.05 else 3
            r = bytearray(seq[p:p+RL])
            if k > 0.97 and p + RL + 300 < L:   # spliced: 75M300N75M
                r = bytearray(seq[p:p+75] + seq[p+375:p+450])
                cig = [(0, 75), (3, 300), (0, 75)]
            elif k > 0.93:                       # soft clip
                r[:10] = b"N" * 10
                cig = [(4, 10), (0, RL - 10)]
            elif k > 0.92:                       # deletion
                r = bytearray(seq[p:p+70] + seq[p+73:p+153])
                cig = [(0, 70), (2, 3), (0, 80)]
            else:
                cig = [(0, RL)]
            m = int(min(3, nmm[i]))
            for j in range(m):
                q = int(mm_pos[i, j])
                if r[q:q+1] != b"N":
                    r[q] = b"A"[0] if r[q] != 65 else 67
            a.query_sequence = r.decode()
            a.cigartuples = cig
            a.query_qualities = quals[i & 63]
            a.next_reference_id = 0
            a.next_reference_start = p + (-200 if rev else 200)
            a.template_length = -350 if rev else 350
            a.set_tags([("NM", m), ("AS", RL - 5 * m), ("RG", f"rg{b}")])
            bam.write(a)
    pysam.index(str(unsorted))
    print("bam", b, n, "reads", flush=True)
