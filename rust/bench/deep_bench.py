"""Deep-BAM (13,700x) GUI bench: 6 BAM tracks. python deep_bench.py <dir> [--prof]
Reports: time until reads show after a jump, event-loop stalls (UI freeze), pan."""
import sys, time, cProfile, pstats, io, threading
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from PySide6.QtWidgets import QApplication
app = QApplication([])
from genomebrowser.backends import genome_tracks as gt
from genomebrowser.widgets import contig_view as cv
d = Path(sys.argv[1]).resolve()
print("rust:", getattr(gt, "_RS", None) is not None)
paints = []
PROF = "--prof" in sys.argv
pr = cProfile.Profile() if PROF else None
orig = cv.ContigCanvas.paintEvent
def timed(self, ev):
    t0 = time.perf_counter(); orig(self, ev); paints.append(time.perf_counter() - t0)
    if "have" in globals(): covs.append(have())
cv.ContigCanvas.paintEvent = timed
covs = []
session = gt.session_path_for(d / "g.fa")
gt.write_session(session, d / "g.fa", [{"path": str(d / "a.gff3")}] +
                 [{"path": str(d / f"d{b}.bam")} for b in range(1, 7)])
panel = cv.ContigViewPanel(session); panel.resize(1600, 1100); panel.show()
t0 = time.time()
while (len(panel.canvas.tracks) < 7 or panel.canvas.model is None) and time.time() - t0 < 60: app.processEvents()
c = panel.canvas
bams = [t for t in c.tracks if t.kind != gt.KIND_ANNOTATION]
def have():
    cache = getattr(c, "_tile_cache", None) or {}
    hv = c.horizontalScrollBar().value(); tw = c.TILE_PX
    ks = [k for k in range(int(hv // tw), int((hv + c._data_w()) // tw) + 1) if k * tw - hv + tw > 0]
    vh = c.viewport().height(); v = c.verticalScrollBar().value()
    shown = [t for i, t in enumerate(c.tracks) if t in bams and i < len(c._extra_spans)
             and c._extra_spans[i][0] - v < vh and c._extra_spans[i][0] + c._extra_spans[i][1] - v > 0]
    present = {}
    for key in list(cache.keys()):
        if key[2] == c.ppb: present.setdefault(key[0], set()).add(key[-1])
    if not shown or not ks: return 1.0
    n = sum(1 for t in shown for k in ks if k in present.get(id(t), ()))
    return n / (len(shown) * len(ks))
def run_for(sec, until=None):
    """process events for sec; return (largest gap between loop turns, time until() first true)."""
    t0 = time.perf_counter(); last = t0; gap = 0; hit = None
    while time.perf_counter() - t0 < sec:
        app.processEvents(); now = time.perf_counter()
        gap = max(gap, now - last); last = now
        if hit is None and until is not None and until(): hit = now - t0
        time.sleep(0.002)
    return gap, hit
def shown_bams():
    vh = c.viewport().height(); v = c.verticalScrollBar().value()
    return [t for i, t in enumerate(c.tracks) if t in bams and i < len(c._extra_spans)
            and c._extra_spans[i][0] - v < vh and c._extra_spans[i][0] + c._extra_spans[i][1] - v > 0]
def reads_all_loaded(a, b):
    return all(t.tile_complete(c.model.ref_id, a, b) for t in shown_bams())
c.show_range(20_000, 28_000); run_for(3)   # 70x place, warm up
if pr: pr.enable()
for label, (a, b) in (("jump to deep 8 kb (113-121 kb)", (113_000, 121_000)),
                      ("jump to deep 8 kb (140-148 kb)", (140_000, 148_000))):
    paints.clear(); covs.clear()
    c.show_range(a, b)
    gap, hit = run_for(12, lambda: have() >= 0.999 and reads_all_loaded(a, b))
    pt = sorted(paints)
    print(f"{label}: read tracks on screen ({len(shown_bams())}) all drawn at {hit if hit is None else round(hit, 2)} s; "
          f"longest UI freeze {1000*gap:.0f} ms; paints {len(pt)} median {1000*pt[len(pt)//2]:.1f} max {1000*pt[-1]:.0f} ms")
sb = c.horizontalScrollBar()
for label, px in (("pan medium 60 px/frame", 60), ("pan fast 150 px/frame", 150)):
    c.show_range(102_000, 110_000); run_for(8, lambda: have() >= 0.999)
    paints.clear(); covs.clear(); t0 = time.perf_counter(); n = 0; worst = 0
    while time.perf_counter() - t0 < 4.0 and c.visible_span()[1] < 158_000:
        s0 = time.perf_counter(); c._mark_view_interaction(); sb.setValue(sb.value() + px); app.processEvents()
        worst = max(worst, time.perf_counter() - s0); n += 1; time.sleep(0.016); app.processEvents()
    wall = time.perf_counter() - t0
    pt = sorted(paints)
    print(f"{label}: {(c.visible_span()[0]-102_000)/wall/1000:.1f} kb/s, worst step {1000*worst:.0f} ms, paints {len(pt)} "
          f"median {1000*pt[len(pt)//2]:.1f} p90 {1000*pt[int(.9*len(pt))]:.1f} max {1000*pt[-1]:.0f} ms; "
          f"reads shown mean {100*sum(covs)/max(1,len(covs)):.0f}%")
if pr:
    pr.disable(); s = io.StringIO(); st = pstats.Stats(pr, stream=s)
    st.sort_stats("tottime").print_stats(25); print(s.getvalue()[-6000:])
