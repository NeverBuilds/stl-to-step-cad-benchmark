"""Score a folder of converted STEP files against the benchmark parts.

    python score_all.py <parts_dir> <results_dir> [--procs 8] [--only angled,gear,...]

<results_dir> holds one file per part, named <part id>.step (for example angled_000.step), made by
converting parts/<part id>/part.stl with the tool you want to test. A missing file counts as a failure.
Writes <results_dir>/scores.jsonl (one line per part) and <results_dir>/summary.txt, and prints the summary.
"""
import argparse, glob, json, os, statistics, sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))


def _score(job):
    pid, part_dir, out = job
    fd = os.open(os.devnull, os.O_WRONLY); os.dup2(fd, 1)   # OCCT's STEP reader prints on stdout
    sys.path.insert(0, HERE)
    from score import score_part
    meta = json.load(open(os.path.join(part_dir, "meta.json")))
    step = os.path.join(out, pid + ".step")
    try:
        s = score_part(os.path.join(part_dir, "truth.step"), step if os.path.exists(step) else None, meta)
    except Exception as e:
        s = dict(id=pid, family=meta["family"], read=False, passed=False, error=f"{e.__class__.__name__}: {e}")
    s["kb"] = os.path.getsize(step) / 1024 if os.path.exists(step) else None
    s["rotated"], s["triangles"] = meta.get("rotated"), meta.get("triangles")
    return s


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def summary(rows):
    fams = sorted({r["family"] for r in rows})
    lines = [f"{'family':10s} {'n':>3s} {'pass':>5s} {'valid':>5s} {'recov%':>7s} {'faces/t':>7s} {'bspl':>5s} {'p99':>8s} {'max':>8s} {'KB':>6s}"]

    def line(name, rs):
        n = len(rs)
        if not n:
            return
        pas = sum(r.get("passed", False) for r in rs)
        val = sum(bool(r.get("valid")) and r.get("solids") == 1 for r in rs)
        rec = med([r.get("analytic_recovered_pct") for r in rs]); fr = med([r.get("face_ratio") for r in rs])
        bs = sum(r.get("bspline_faces", 0) or 0 for r in rs)
        p99 = med([max(r.get("dev_p99", 0), r.get("rev_p99", 0)) if r.get("read") else None for r in rs])
        mx = med([max(r.get("dev_max", 0), r.get("rev_max", 0)) if r.get("read") else None for r in rs])
        kb = med([r.get("kb") for r in rs])
        f = lambda v, fmt: (fmt % v) if v is not None else "-"
        lines.append(f"{name:10s} {n:3d} {100 * pas / n:4.0f}% {100 * val / n:4.0f}% {f(rec, '%7.2f')} {f(fr, '%7.2f')} {bs:5d} "
                     f"{f(p99, '%8.4f')} {f(mx, '%8.4f')} {f(kb, '%6.0f')}")

    for fam in fams:
        line(fam, [r for r in rows if r["family"] == fam])
    line("ALL", rows)
    lines.append("pass = one valid solid, volume within 1 %, >= 95 % of the CAD's analytic surface area recovered as the same "
                 "surface, worst point <= 0.1 mm. recov%, faces/t (result faces per CAD face), p99 and max (mm, worse direction) "
                 "and KB are medians; bspl = B-spline faces over all results.")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("parts"); ap.add_argument("results")
    ap.add_argument("--procs", type=int, default=min(8, os.cpu_count() or 4)); ap.add_argument("--only", default="")
    a = ap.parse_args()
    parts = sorted(d for d in glob.glob(os.path.join(a.parts, "*")) if os.path.exists(os.path.join(d, "meta.json")))
    if a.only:
        parts = [d for d in parts if os.path.basename(d).rsplit("_", 1)[0] in a.only.split(",")]
    jobs = [(os.path.basename(d), d, a.results) for d in parts]
    with ProcessPoolExecutor(a.procs) as ex:
        rows = list(ex.map(_score, jobs))
    rows.sort(key=lambda r: r["id"])
    with open(os.path.join(a.results, "scores.jsonl"), "w") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")
    s = summary(rows)
    open(os.path.join(a.results, "summary.txt"), "w").write(s + "\n")
    print(s)


if __name__ == "__main__":
    main()
