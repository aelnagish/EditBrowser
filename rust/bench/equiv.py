"""Python path vs compiled path on one BAM: identical reads, rows, mismatches, depth,
coverage cache. python equiv.py <bam>  (runs itself twice and compares)"""
import sys, os, subprocess, pickle, hashlib, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
if __name__ == "__main__" and len(sys.argv) == 2:
    outs = []
    for flag in ("0", "1"):
        env = dict(os.environ, GENOMEBROWSER_RUST=flag)
        subprocess.run([sys.executable, __file__, sys.argv[1], os.path.join(tempfile.gettempdir(), f"gf_equiv{flag}.pkl")], env=env, check=True)
        outs.append(pickle.load(open(os.path.join(tempfile.gettempdir(), f"gf_equiv{flag}.pkl"), "rb")))
    a, b = outs
    assert a.keys() == b.keys()
    bad = [k for k in a if a[k] != b[k]]
    print("compared", len(a), "results;", "ALL IDENTICAL" if not bad else f"DIFFERENT: {bad}")
    sys.exit(1 if bad else 0)
def main():
    import numpy as np
    from genomebrowser.backends import genome_tracks as gt, alignment_style as style
    bam = Path(sys.argv[1])
    print("rust active:", gt.rust_active())
    ref = "".join(l.strip() for l in open(bam.parent / "g.fa") if not l.startswith(">"))
    def h(x): return hashlib.sha1(pickle.dumps(x)).hexdigest()
    res = {}
    tr = gt.IndexedBamTrack(bam)
    T = tr.TILE
    region_le, region_fs = [], []
    for t in (3, 4, 5, 6, 7):
        items, cut = tr._decode_tile(tr._bam, "chr1", t)
        res[f"t{t}.n"] = (len(items), cut, tr._density[("chr1", t)])
        res[f"t{t}.fields"] = h([(it.start, it.end, it.strand, it.mapq, it.secondary) for it in items])
        sub = items[:: max(1, len(items) // 5000)]
        res[f"t{t}.detail"] = h([(it.name, it.ref_blocks, it.blocks, it.ins, it.seq, it.score, it.info,
                                  style.flag(it), style.mate(it), style.clips(it), style.insertions(it),
                                  list(style.qualities(it)), style.all_tags(it), style.tag(it, "NM"),
                                  style.tag(it, "ZZ"), gt.item_junctions(it), gt._pair_span(it, "chr1"))
                                 for it in sub])
        res[f"t{t}.details_rows"] = h([style.details(it, chrom="chr1") for it in sub[:300]])
        for fi, settings in enumerate(({}, {"min_mapq": 10, "hide_secondary": True}, {"hide_duplicates": False, "hide_qcfail": False})):
            _k, keep = style.read_filter(settings)
            pf = gt._prepare_tile(items, t * T, T, keep)
            shown = pf.kept if keep is not None else pf
            (fbs, fbe), (fs0, fdepth) = shown.prepared
            res[f"t{t}.filt{fi}"] = h(([(it.start, it.end, it.name) for it in shown][::7], len(shown), fbs.tolist(), fbe.tolist(), fdepth.tolist()))
            fix = gt.ChromIndex(shown)
            res[f"t{t}.filt{fi}.ix"] = h((fix.starts.tolist(), fix.ends.tolist(), [it.start for it in fix.items] == fix.starts.tolist(), [it.end for it in fix.items] == fix.ends.tolist()))
        pre = gt._prepare_tile(list(items), t * T, T)
        (bs, be), (s0, depth) = pre.prepared
        res[f"t{t}.blocks"] = h((bs.tolist(), be.tolist())); res[f"t{t}.depth"] = h((s0, depth.tolist()))
        ix = gt.ChromIndex(list(items))
        res[f"t{t}.rows"] = h(gt.pack_rows(ix.starts, ix.ends))
        rows = gt._pack_right(ix.starts, ix.ends, region_le, region_fs)
        res[f"t{t}.right"] = h((rows, list(region_le), list(region_fs)))
        gt.prime_mismatches(sub, ref)
        res[f"t{t}.mm"] = h([it._mm[1:] for it in sub])
        res[f"t{t}.mm_cut"] = h([gt.mismatches_against(it, ref, t * T + 100, t * T + 9000, offsets=True) for it in sub[:2000]])
    for t in (2, 1, 0):   # grow left
        items, _ = tr._decode_tile(tr._bam, "chr1", t)
        ix = gt.ChromIndex(list(items))
        rows = gt._pack_left(ix.starts, ix.ends, region_le, region_fs)
        res[f"left{t}"] = h((rows, list(region_le), list(region_fs)))
    for t in (0, 4, 5, 11):
        tr._probes.clear(); tr._probe_job("chr1", t); res[f"probe{t}"] = tr._probes[("chr1", t)]
    # region API as the view uses it
    got = tr.fetch("chr1", 112_000, 121_000)
    res["fetch"] = h(sorted((it.start, it.end, it.name, row) for it, row in got))
    res["cov"] = h(tr.coverage("chr1", 100_000, 130_000, 800).tolist())
    res["junc"] = h(tr.junctions("chr1", 0, 300_000).tolist())
    cache = gt.coverage_cache_path(bam)
    if cache.exists(): cache.unlink()
    for workers in (1, 2):
        gt.build_bam_coverage(bam, workers=workers, shard_bp=70_000)
        d = np.load(cache)
        res[f"cache{workers}"] = h({k: d[k].tolist() for k in sorted(d.files) if k != "__mtime__"})
    pickle.dump(res, open(sys.argv[2], "wb"))


if __name__ == "__main__":
    main()
