"""Time each BAM stage of GenomeBrowser on a deep tile (pure Python path)."""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np, pysam
from genomebrowser.backends import genome_tracks as gt
bam_path = Path(sys.argv[1])
ref = "".join(l.strip() for l in open(bam_path.parent / "g.fa") if not l.startswith(">"))
tr = gt.IndexedBamTrack(bam_path)
bam = pysam.AlignmentFile(str(bam_path), threads=tr.HTS_THREADS)
def tm(label, fn, n=1):
    t = time.perf_counter()
    for _ in range(n): r = fn()
    print(f"{label:38s} {1000*(time.perf_counter()-t)/n:9.1f} ms", flush=True)
    return r
T = tr.TILE
for t in (4, 2):   # 100-125 kb: deep;  50-75 kb: 70x
    print(f"--- tile {t} ({t*T}-{(t+1)*T})")
    tm("pysam bare iteration", lambda: sum(1 for _ in bam.fetch("chr1", t*T, (t+1)*T)))
    items, cut = tm("_decode_tile", lambda: tr._decode_tile(bam, "chr1", t))
    print("   kept", len(items), "truncated", cut, "density", tr._density[("chr1", t)])
    prep = tm("_prepare_tile (index+blocks+depth)", lambda: gt._prepare_tile(list(items), t*T, T))
    ix = gt.ChromIndex(list(prep))
    tm("_pack_right", lambda: gt._pack_right(ix.starts, ix.ends, [], []))
    tm("_pack_left", lambda: gt._pack_left(ix.starts, ix.ends, [], []))
    sub = ix.items[:6000]
    def mm():
        for it in sub: it._mm = None
        gt.prime_mismatches(sub, ref)
    tm("prime_mismatches 6000 reads", mm)
    tm("ref_blocks 6000 (fresh)", lambda: [gt.BamItem(it.seg).ref_blocks for it in sub])
tm("probe job", lambda: tr._probe_job("chr1", 4))
t0 = time.perf_counter()
gt.build_bam_coverage(bam_path, workers=1)
print("build_bam_coverage (1 worker)", round(time.perf_counter() - t0, 2), "s")
