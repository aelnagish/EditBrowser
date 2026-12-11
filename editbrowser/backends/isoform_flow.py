"""Isoforms of a gene from the reads, the way StringTie builds them.

1. A splice graph over the gene: the stretches between splice sites are nodes, the
   reads running on from one stretch to the next and the junctions are edges. Each
   edge carries the reads that cross it, each node the depth it holds all along.
2. The heaviest path: the run from a first to a last stretch whose weakest edge or
   stretch carries the most reads. Read links are kept: two junctions are only put
   in one isoform when the reads that reach both show them together (a long read,
   or a short read spanning two close junctions), and the same for a junction and
   an intron kept after it.
3. Its abundance is that weakest part: those reads are taken off every edge and
   stretch of the path, and the next heaviest path is found in what is left, until
   the reads left are too few. Each read is so counted once, and the isoforms' read
   numbers add up to the gene's (their shares are comparable between rows).
4. An intron kept in an isoform needs reads all along it (no gap) and a fair share
   of the reads that splice it out; a little pre-mRNA depth is not an isoform.

Everything here is plain Python + numpy (no extra tool), and only needs the junction
counts, the depth per base and a sample of the spliced reads (for the links).
"""

from __future__ import annotations

import numpy as np

MIN_READS = 3             # a junction, stretch or isoform needs at least this many reads
JUNCTION_SHARE = 0.03     # a junction carries this share of the depth at its ends
ISOFORM_SHARE = 0.05      # an isoform carries this share of the heaviest one
RETAIN_SHARE = 0.2        # a kept intron: depth all along it vs the reads splicing it out
RETAIN_WEIGHT = 0.5       # an unspliced intron's depth when choosing paths
PRE_MRNA_FOLD = 2.0       # … and this many times the depth in the gene's other introns
ANCHOR = 8                # bases a read must reach past a site to tell what it does there
LINK_MIN_READS = 5        # reads that reach both events before their link is judged
LINK_MAX_SHARE = 0.02     # … and two events are not one isoform when at most this share
                          #     of those reads shows them together
COVER_RUN = 10            # bases: shorter dips or bumps of the depth make no stretch
GAP = 50                  # bases without reads that split a stretch (StringTie -g)
END_DROP = 0.5            # a stretch is an isoform's end where under half its reads go on
MAX_PATHS = 40            # paths taken off the graph at most (safety)
MAX_ISOFORMS = 10         # isoforms offered


def read_chain(start: int, end: int, junctions) -> tuple:
    """One spliced read for the links: its extent and its junctions."""
    return (int(start), int(end), tuple(sorted((int(a), int(b)) for a, b in junctions)))


class _Links:
    """What the spliced reads say about two events following each other."""

    def __init__(self, chains) -> None:
        self.chains = [c for c in chains if c[2]]
        self.by_j: dict = {}
        for k, (_s, _e, js) in enumerate(self.chains):
            for j in js:
                self.by_j.setdefault(j, []).append(k)
        self._memo: dict = {}

    def _judge(self, yes: int, total: int) -> bool:
        return not (total >= LINK_MIN_READS and yes <= LINK_MAX_SHARE * total)

    def junctions(self, j1, j2) -> bool:
        """Can junction ``j2`` follow ``j1`` (``j1`` upstream) in one isoform?"""
        key = ("j", j1, j2)
        got = self._memo.get(key)
        if got is None:
            seen: set = set()
            yes = 0
            for k in self.by_j.get(j1, ()):          # reads of j1 that reach j2's start
                s, e, js = self.chains[k]
                if e >= j2[0] + ANCHOR:
                    seen.add(k)
                    yes += j2 in js
            for k in self.by_j.get(j2, ()):          # reads of j2 that reach back to j1
                s, e, js = self.chains[k]
                if s <= j1[1] - ANCHOR and k not in seen:
                    seen.add(k)
                    yes += j1 in js
            got = self._memo[key] = self._judge(yes, len(seen))
        return got

    def runs_on(self, j1, x: int) -> bool:
        """Can the reads run on unspliced over ``x`` after junction ``j1``?"""
        key = ("x", j1, x)
        got = self._memo.get(key)
        if got is None:
            total = yes = 0
            for k in self.by_j.get(j1, ()):
                s, e, js = self.chains[k]
                if e >= x + ANCHOR:
                    total += 1
                    yes += not any(a <= x < b for a, b in js if a >= j1[1])
            got = self._memo[key] = self._judge(yes, total)
        return got


def _distinct(found: list, kept: dict, depth_at, seg_cap, seg_mean,
              min_reads: int, annotated=frozenset()) -> list:
    """Keep an isoform only when it has an event of its own that the reads back
    well (a junction the heavier isoforms do not use, carried by a tenth of the
    depth at its ends, or an intron of theirs that it keeps) and every intron it
    keeps has unspliced reads all along it, a fair share of the reads splicing it
    out. Others are reads left over by uneven junction counts, stitched together
    through introns: their reads go to the heaviest isoform holding their
    junctions. The gene's own transcripts (``annotated`` intron chains) always
    stay."""
    found = sorted(found, key=lambda x: -x["reads"])
    inner = {k: seg_cap(*k) for k in kept}         # unspliced depth all along
    level = {k: seg_mean(*k) for k in kept}        # … and on average

    # introns: junctions most reads at them splice (a minor junction inside an
    # exon is no intron the other isoforms keep)
    real = {k for k, n in kept.items() if n >= level[k]}

    def background(k) -> float:
        """The unspliced depth the gene's other introns have (pre-mRNA, the lowest
        of them): a kept intron must stand out from it."""
        rest = [level[j] for j in real if j != k and (j[1] <= k[0] or k[1] <= j[0])]
        return min(rest) if rest else 0.0

    out: list = []
    for k, x in enumerate(found):
        used = {j for y in out for j in y["introns"]}
        own, ok = not out, True
        if x["introns"] in annotated:          # a transcript the gene has: a guide
            out.append(x)
            continue
        for a, b in x["introns"]:
            if (a, b) in used:
                continue
            n = kept.get((a, b), 0.0)
            if n >= max(min_reads, 0.1 * max(depth_at(a - 1), depth_at(b))):
                own = True
        for (a, b), n in kept.items():
            if any(s <= a and b <= e for s, e in x["exons"]):
                need = max(min_reads, RETAIN_SHARE * n,
                           PRE_MRNA_FOLD * background((a, b)))
                if min(inner[(a, b)], depth_at(a), depth_at(b - 1)) >= need:
                    own = own or (a, b) in used
                elif (a, b) in real:
                    ok = False            # kept through an intron the reads splice
        if own and ok:
            out.append(x)
            continue
        mine = set(x["introns"])
        homes = [y for y in out + found[k + 1:] if mine <= set(y["introns"])]
        home = next((y for y in homes if y["introns"] in annotated),
                    homes[0] if homes else None)
        if home is None and out:
            home = out[0]
        if home is not None:
            home["reads"] += x["reads"]
    return out


def _quantify(found: list, kept: dict, segs, inside, cov, cov_start: int) -> list:
    """The reads of each isoform, fitted to all the counts at once (non-negative
    least squares): each junction's reads are the sum of the isoforms that splice
    it, and the depth of a stretch inside a junction is the sum of the isoforms that
    run through it unspliced. A greedy pass alone leaves an isoform that shares a
    junction with a heavier one too few reads."""
    if not found:
        return found
    rows, ys = [], []
    for jn, n in kept.items():
        rows.append([1.0 if jn in x["introns"] else 0.0 for x in found])
        ys.append(float(n))
    for i, (a, b) in enumerate(segs):
        if not inside[i]:
            continue
        part = cov[max(0, a - cov_start):max(0, b - cov_start)]
        if not len(part):
            continue
        rows.append([1.0 if i in x["_nodes"] and
                     any(s <= a and b <= e for s, e in x["exons"]) else 0.0
                     for x in found])
        ys.append(float(part.mean()))
    A, y = np.array(rows), np.array(ys)
    x = np.array([max(1.0, f["reads"]) for f in found])
    ata, aty = A.T @ A, A.T @ y
    for _ in range(2000):                    # multiplicative updates (Lee & Seung)
        x *= aty / np.maximum(ata @ x, 1e-9)
    for f, v in zip(found, x):
        f["reads"] = float(v)
    # the depth along a gene is seldom even (here 225 reads at the 5' end, 32-76
    # on the introns near the 3' end: BLGH_02158), and one fit for the whole gene
    # then gives an isoform 0 reads although 69 reads splice its own junction. An
    # isoform keeps at least the reads of the junction only it has
    for f in found:
        own = [n for jn, n in kept.items() if jn in f["introns"] and
               not any(jn in g["introns"] for g in found if g is not f)]
        if own:
            f["reads"] = max(f["reads"], float(min(own)))
    return found


def flow_isoforms(gene, junctions: dict, cov, cov_start: int, chains=(), *,
                  min_reads: int = MIN_READS, annotated=()) -> list[dict]:
    """The isoforms the reads carry, heaviest first: dicts with ``exons``,
    ``introns``, ``reads`` (the reads assigned to it) and ``share`` (its part of all
    the gene's assigned reads). ``junctions``: {(start, end): reads} on the gene's
    strand; ``cov``: depth per base from ``cov_start``; ``chains``: spliced reads
    as ``read_chain`` tuples (a sample is enough); ``annotated``: the intron chains
    of the gene's transcripts (like StringTie's guides, never filtered out)."""
    cov = np.asarray(cov, dtype=float)
    lo, hi = int(gene.start), int(gene.end)
    n_cov = len(cov)

    def depth_at(x: int) -> float:
        i = x - cov_start
        return float(cov[i]) if 0 <= i < n_cov else 0.0

    def seg_cap(a: int, b: int) -> float:
        part = cov[max(0, a - cov_start):max(0, b - cov_start)]
        if not len(part):
            return 0.0
        k = max(0, int(len(part) * 0.05) - 1)       # its lowest depth (5th percentile)
        return float(np.partition(part, k)[k])

    # 1) the junctions worth a node: enough reads, and a fair share of the depth
    kept: dict = {}
    for (a, b), n in (junctions or {}).items():
        if not (lo < a < b < hi) or b - a < 20 or n < min_reads:
            continue
        if n >= JUNCTION_SHARE * max(depth_at(a - 1), depth_at(b)):
            kept[(int(a), int(b))] = float(n)
    if not kept:
        return []
    # stretches also end where the reads stop for GAP bases or more (shorter holes
    # at a low depth are chance; flickers shorter than COVER_RUN bases are ignored)
    edges_cov: set = set()
    base0 = max(lo, cov_start)
    part = cov[max(0, lo - cov_start):max(0, hi - cov_start)] >= 1
    holes = np.nonzero(np.diff(np.concatenate(([1], part.astype(np.int8), [1]))))[0]
    for h0, h1 in zip(holes[::2], holes[1::2]):          # runs without reads
        if h1 - h0 < GAP and h0 > 0 and h1 < len(part):
            part[h0:h1] = True
    if len(part) > 1:
        last = None
        for i in (np.nonzero(part[1:] != part[:-1])[0] + 1):
            x = int(i) + base0
            if last is None or x - last >= COVER_RUN:
                edges_cov.add(x)
                last = x
    cuts = sorted({lo, hi} | {x for k in kept for x in k}
                  | {x for x in edges_cov if lo < x < hi})
    segs = [(a, b) for a, b in zip(cuts, cuts[1:]) if b > a]
    n_seg = len(segs)
    cap = [seg_cap(a, b) for a, b in segs]
    inside = [0.0] * len(segs)                 # reads splicing over each stretch
    for i, (a, b) in enumerate(segs):
        over = sum(n for (x, y), n in kept.items() if x <= a and b <= y)
        inside[i] = over
        if over:                               # intronic: kept only with real depth
            if cap[i] < RETAIN_SHARE * over or cap[i] < min_reads:
                cap[i] = 0.0
        else:                                  # exonic: only a true gap breaks it
            seg = part[max(0, a - base0):max(0, b - base0)]
            cap[i] = max(cap[i], 1.0) if len(seg) and seg.mean() >= 0.5 else 0.0
    at_end = {b: i for i, (_a, b) in enumerate(segs)}
    at_start = {a: i for i, (a, _b) in enumerate(segs)}
    run = {}                                   # i -> reads running on into i + 1
    for i in range(n_seg - 1):
        if cap[i] > 0 and cap[i + 1] > 0:
            x = segs[i][1]
            w = min(depth_at(x - 1), depth_at(x))
            if not (inside[i] or inside[i + 1]):
                w = max(w, 1.0)               # exon on exon: the reads go on
            if w >= (min_reads if inside[i] or inside[i + 1] else 1):
                run[i] = w
    jump: dict = {}                            # i -> {junction: (j node, reads)}
    for (a, b), n in kept.items():
        i, j = at_end.get(a), at_start.get(b)
        if i is not None and j is not None and cap[i] > 0 and cap[j] > 0:
            jump.setdefault(i, {})[(a, b)] = [j, n]
    # where isoforms start and end: a stretch nothing runs into (or out of), or one
    # where most of the reads start (end): the depth drops at its edge
    into = {i: 0.0 for i in range(n_seg)}
    outof = {i: 0.0 for i in range(n_seg)}
    for i, w in run.items():
        outof[i] += w
        into[i + 1] += w
    for i, d in jump.items():
        for j, n in d.values():
            outof[i] += n
            into[j] += n
    sources = [i for i in range(n_seg) if cap[i] > 0 and (
        into[i] == 0 or into[i] < END_DROP * depth_at(segs[i][0]))]
    sinks = {i for i in range(n_seg) if cap[i] > 0 and (
        outof[i] == 0 or outof[i] < END_DROP * depth_at(segs[i][1] - 1))}
    # a first or last stretch thins out towards the gene's ends: its depth there
    # does not limit the isoform (its edges do)
    for i in set(sources) | sinks:
        a, b = segs[i]
        part = cov[max(0, a - cov_start):max(0, b - cov_start)]
        if len(part):
            cap[i] = max(cap[i], float(part.max()))
    links = _Links(chains)

    def pick(i: int) -> float:
        """A stretch's reads when choosing a path: an intron kept unspliced counts
        at RETAIN_WEIGHT, so a path keeps an intron only when clearly more reads
        run through it than splice it (short reads cannot tell which unspliced
        reads go with which junctions; the fit below gives the real numbers)."""
        return cap[i] * RETAIN_WEIGHT if inside[i] else cap[i]

    def heaviest(must=None):
        """(weakest reads, path as [(node, junction or None)]) or None; with
        ``must``, the heaviest path that takes that junction."""
        best: list = [dict() for _ in range(n_seg)]   # node -> {(last j, has must):
        for s in sources:                              #          (bott, sum, back)}
            if cap[s] > 0:
                best[s][(None, must is None)] = (pick(s), 0.0, None)
        done = None
        for i in range(n_seg):
            for key, (bott, tot, _back) in list(best[i].items()):
                last, has = key
                here = (i, key)
                if has and i in sinks and (done is None or (bott, tot) > done[:2]):
                    done = (bott, tot, here)
                w = run.get(i, 0.0)
                if w > 0 and cap[i + 1] > 0 and (last is None or links.runs_on(last, segs[i][1])):
                    v = (min(bott, w, pick(i + 1)), tot + w, here)
                    old = best[i + 1].get(key)
                    if old is None or v[:2] > old[:2]:
                        best[i + 1][key] = v
                for jn, (j, n) in jump.get(i, {}).items():
                    if n <= 0 or cap[j] <= 0:
                        continue
                    if last is not None and not links.junctions(last, jn):
                        continue
                    v = (min(bott, n, pick(j)), tot + n, here)
                    nk = (jn, has or jn == must)
                    old = best[j].get(nk)
                    if old is None or v[:2] > old[:2]:
                        best[j][nk] = v
        if done is None or done[0] <= 0:
            return None
        path, at = [], done[2]
        while at is not None:
            i, key = at
            bott, tot, back = best[i][key]
            path.append((i, key[0]))
            at = back
        path.reverse()
        # the junction taken into each node (the state's "last" changes there)
        out, prev = [], None
        for i, last in path:
            out.append((i, last if last != prev else None))
            prev = last
        return done[0], out

    def to_isoform(path, flow) -> dict:
        exons: list = []
        for i, via in path:
            a, b = segs[i]
            if exons and via is None and exons[-1][1] == a:
                exons[-1][1] = b
            else:
                exons.append([a, b])
        # its ends where its reads start and stop, not the gene's
        thr = max(min_reads, 0.1 * flow)
        f0, l0 = exons[0], exons[-1]
        part = cov[max(0, f0[0] - cov_start):max(0, f0[1] - cov_start)]
        hits = np.nonzero(part >= thr)[0]
        if len(hits):
            f0[0] += int(hits[0])
        part = cov[max(0, l0[0] - cov_start):max(0, l0[1] - cov_start)]
        hits = np.nonzero(part >= thr)[0]
        if len(hits):
            l0[1] = l0[0] + int(hits[-1]) + 1
        ex = [(a, b) for a, b in exons if b > a]
        return {"exons": ex, "introns": tuple((x[1], y[0]) for x, y in zip(ex, ex[1:])),
                "reads": flow, "_nodes": {i for i, _via in path}}

    cap0, run0 = list(cap), dict(run)
    jump0 = {i: {k: list(v) for k, v in d.items()} for i, d in jump.items()}
    found: list = []
    first = None
    for _ in range(MAX_PATHS):
        got = heaviest()
        if got is None:
            break
        flow, path = got
        if first is None:
            first = flow
        if flow < min_reads or flow < ISOFORM_SHARE * first:
            break
        # take its reads off every stretch and edge it uses
        for k, (i, via) in enumerate(path):
            cap[i] = max(0.0, cap[i] - flow)
            if k:
                p = path[k - 1][0]
                if via is None:
                    run[p] = max(0.0, run.get(p, 0.0) - flow)
                else:
                    jump[p][via][1] = max(0.0, jump[p][via][1] - flow)
        if not any(via is not None for _i, via in path):
            continue                             # unspliced through: not an isoform
        x = to_isoform(path, flow)
        if not any(y["introns"] == x["introns"] for y in found):
            found.append(x)
    # the heaviest path through each strong junction, in the whole graph: an
    # isoform that shares a weaker junction with a heavier one finds it used up in
    # the pass above (StringTie keeps every well supported junction in an isoform)
    cap[:], run = cap0, run0
    jump = jump0
    for jn, n in sorted(kept.items(), key=lambda kv: -kv[1]):
        if n < max(min_reads, 0.1 * max(depth_at(jn[0] - 1), depth_at(jn[1]))):
            continue
        got = heaviest(must=jn)
        if got is not None and got[0] >= min_reads:
            x = to_isoform(got[1], got[0])
            if not any(y["introns"] == x["introns"] for y in found):
                found.append(x)
    # the gene's own transcripts are always candidates (StringTie's guides): an
    # isoform that shares every junction with heavier ones has none left above
    for chain in annotated:
        chain = tuple(tuple(int(v) for v in j) for j in chain)
        if not chain or any(y["introns"] == chain for y in found) or \
                not all(j in kept for j in chain):
            continue
        bounds = [lo] + [v for j in chain for v in j] + [hi]
        path = []
        for k in range(0, len(bounds), 2):
            a, b = bounds[k], bounds[k + 1]
            for i, (x, y) in enumerate(segs):
                if a <= x and y <= b:
                    path.append((i, chain[k // 2 - 1] if k and x == a else None))
        x = to_isoform(path, min(kept[j] for j in chain))
        if x["introns"] == chain:
            found.append(x)
    # a path that starts or ends inside the gene (its reads thin out there) is
    # carried on along the annotated transcript it follows (StringTie's guides),
    # so a fragment and its whole isoform count as one
    chains = [tuple(tuple(int(v) for v in j) for j in c) for c in annotated if c]
    if chains:
        merged: list = []
        for x in found:
            mine = set(x["introns"])
            chain = max(chains, key=lambda c: len(mine & set(c)))
            bounds = [lo] + [v for j in chain for v in j] + [hi]
            gex = [(bounds[k], bounds[k + 1]) for k in range(0, len(bounds), 2)]
            ex = [list(e) for e in x["exons"]]
            for k, (a, b) in enumerate(gex):
                if a <= ex[0][0] < b and k:
                    ex[0][0] = a
                    ex = [list(e) for e in gex[:k]] + ex
                    break
            for k, (a, b) in enumerate(gex):
                if a < ex[-1][1] <= b and k < len(gex) - 1:
                    ex[-1][1] = b
                    ex = ex + [list(e) for e in gex[k + 1:]]
                    break
            if len(ex) != len(x["exons"]):
                x = {"exons": [tuple(e) for e in ex], "reads": x["reads"],
                     "introns": tuple((p[1], q[0]) for p, q in zip(ex, ex[1:])),
                     "_nodes": {i for i, (a, b) in enumerate(segs)
                                if any(s0 <= a and b <= e0 for s0, e0 in ex)}}
            same = next((y for y in merged if y["introns"] == x["introns"]), None)
            if same is None:
                merged.append(x)
            else:
                same["reads"] += x["reads"]
        found = merged
    found = _quantify(found, kept, segs, inside, cov, cov_start)

    def seg_mean(a: int, b: int) -> float:
        part = cov[max(0, a - cov_start):max(0, b - cov_start)]
        return float(part.mean()) if len(part) else 0.0

    found = _distinct(found, kept, depth_at, seg_cap, seg_mean, min_reads,
                      {tuple(c) for c in annotated})
    top = max((x["reads"] for x in found), default=0.0)
    found = [x for x in found
             if x["reads"] >= min_reads and x["reads"] >= ISOFORM_SHARE * top]
    total = sum(x["reads"] for x in found) or 1.0
    for x in found:
        x["share"] = x["reads"] / total
    found.sort(key=lambda x: -x["reads"])
    for x in found:
        x.pop("_nodes", None)
    return found
