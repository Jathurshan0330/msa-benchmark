"""Align every data/inputs/<fam>.fa with each MSA tool, logging runtime, peak memory and validity.

Outputs: results/alignments/<method>/<fam>.fa, results/runs.csv, results/tool_versions.txt
With --dataset balibase: data/balibase/inputs -> results/balibase/{alignments,runs.csv,tool_versions.txt}
Restartable: runs whose output already exists are skipped.
"""

import argparse
import csv
import importlib.metadata
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import psutil
from tqdm import tqdm

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(sys.prefix) / "bin"
DATASETS = {
    "homstrad": dict(inputs=ROOT / "data" / "inputs", results=ROOT / "results"),
    "balibase": dict(inputs=ROOT / "data" / "balibase" / "inputs", results=ROOT / "results" / "balibase"),
}
INPUT_DIR = DATASETS["homstrad"]["inputs"]
RESULTS = DATASETS["homstrad"]["results"]
RUNS_CSV = RESULTS / "runs.csv"
RUNS_FIELDS = ["family", "method", "runtime_s", "peak_mem_mb", "returncode", "status"]

# argv templates run inside a temp dir containing in.fa; "stdout" means the alignment is written to stdout.
METHODS = {
    "clustalw": dict(argv=["clustalw", "-INFILE=in.fa", "-OUTFILE=out.fa", "-OUTPUT=FASTA", "-QUIET"]),
    "clustalo": dict(argv=["clustalo", "-i", "in.fa", "-o", "out.fa", "--outfmt=fasta", "--force", "--threads=1"]),
    "muscle5": dict(argv=["muscle", "-align", "in.fa", "-output", "out.fa", "-threads", "1"]),
    "mafft": dict(argv=["mafft", "--auto", "--thread", "1", "in.fa"], stdout=True),
    "center_star": dict(argv=[sys.executable, str(ROOT / "src" / "center_star.py"), "in.fa", "out.fa"],
                        absolute=True),
}
CONDA_PACKAGES = {"clustalw": "clustalw", "clustalo": "clustalo", "muscle5": "muscle", "mafft": "mafft",
                  "center_star": "biopython"}

# A child forked from this Python process inherits its peak-RSS counter (~20 MB), so short runs can't be
# measured directly. GNU time is tiny, and its %M is the true peak of the tool it forks.
GNU_TIME = ["/usr/bin/time", "-f", "%M", "-o"]


def read_maxrss_kb(path):
    try:
        return int(path.read_text().split()[-1])
    except (OSError, ValueError, IndexError):
        return 0


def read_fasta(path):
    recs, cur = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = line[1:].split()[0]
                if cur in recs:
                    raise ValueError(f"duplicate ID {cur}")
                recs[cur] = []
            elif line and cur is not None:
                recs[cur].append(line)
    return {k: "".join(v) for k, v in recs.items()}


def validate(out_path, inp):
    """Return None if the alignment is consistent with the input, else a reason string."""
    try:
        aln = read_fasta(out_path)
    except (ValueError, UnicodeDecodeError) as e:
        return f"unparseable output: {e}"
    if set(aln) != set(inp):
        return f"ID mismatch: missing {sorted(set(inp) - set(aln))}, extra {sorted(set(aln) - set(inp))}"
    if len({len(s) for s in aln.values()}) != 1:
        return "rows have unequal lengths"
    for sid, seq in inp.items():
        if aln[sid].upper().replace("-", "").replace(".", "") != seq:
            return f"{sid}: ungapped row differs from input"
    return None


def tree_rss(proc):
    total = 0
    for p in [proc] + proc.children(recursive=True):
        try:
            total += p.memory_info().rss
        except psutil.Error:
            pass
    return total


def kill_group(pid):
    try:
        os.killpg(pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        pass


def run_one(fam, method, timeout):
    spec = METHODS[method]
    inp_path = INPUT_DIR / f"{fam}.fa"
    final = RESULTS / "alignments" / method / f"{fam}.fa"
    row = dict(family=fam, method=method, runtime_s=float("nan"), peak_mem_mb=float("nan"),
               returncode="", status="failed")
    note = ""

    with tempfile.TemporaryDirectory(prefix=f"msa_{method}_") as tmp:
        tmp = Path(tmp)
        shutil.copy(inp_path, tmp / "in.fa")
        argv = list(spec["argv"]) if spec.get("absolute") else [str(BIN / spec["argv"][0])] + spec["argv"][1:]
        out_tmp = tmp / "out.fa"
        stdout_path = out_tmp if spec.get("stdout") else tmp / "stdout.txt"

        with open(stdout_path, "w") as so, open(tmp / "stderr.txt", "w") as se:
            t0 = time.perf_counter()
            proc = subprocess.Popen(GNU_TIME + [str(tmp / "maxrss.txt")] + argv, cwd=tmp,
                                    stdin=subprocess.DEVNULL, stdout=so, stderr=se, start_new_session=True)
            try:
                ps = psutil.Process(proc.pid)
            except psutil.NoSuchProcess:
                ps = None
            peak, timed_out = 0, False
            while proc.poll() is None:
                if time.perf_counter() - t0 > timeout:
                    kill_group(proc.pid)
                    proc.wait()
                    timed_out = True
                    break
                if ps is not None:
                    try:
                        peak = max(peak, tree_rss(ps))
                    except psutil.Error:
                        pass
                time.sleep(0.01)
            runtime = time.perf_counter() - t0
            kill_group(proc.pid)

        peak = max(peak, read_maxrss_kb(tmp / "maxrss.txt") * 1024)
        row.update(runtime_s=round(runtime, 4), peak_mem_mb=round(peak / 2**20, 2),
                   returncode=proc.returncode)
        if timed_out:
            row["status"] = "timeout"
        elif proc.returncode != 0 or not out_tmp.exists() or out_tmp.stat().st_size == 0:
            row["status"] = "failed"
            note = (tmp / "stderr.txt").read_text(errors="replace").strip()[-300:]
        else:
            reason = validate(out_tmp, read_fasta(inp_path))
            row["status"] = "invalid" if reason else "ok"
            note = reason or ""
            final.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(out_tmp), final)
    return row, note


def write_versions():
    meta = Path(sys.prefix) / "conda-meta"
    lines = []
    for method, pkg in CONDA_PACKAGES.items():
        hits = [json.loads(p.read_text()) for p in meta.glob(f"{pkg}-*.json")]
        hits = [h for h in hits if h.get("name") == pkg]
        if hits:
            version = hits[0]["version"]
        else:
            try:
                version = importlib.metadata.version(pkg)
            except importlib.metadata.PackageNotFoundError:
                version = "NOT INSTALLED"
        lines.append(f"{method}\t{pkg}\t{version}")
    (RESULTS / "tool_versions.txt").write_text("\n".join(lines) + "\n")


def set_dataset(name):
    global INPUT_DIR, RESULTS, RUNS_CSV
    INPUT_DIR = DATASETS[name]["inputs"]
    RESULTS = DATASETS[name]["results"]
    RUNS_CSV = RESULTS / "runs.csv"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dataset", choices=list(DATASETS), default="homstrad")
    ap.add_argument("--methods", nargs="+", default=list(METHODS), choices=list(METHODS))
    ap.add_argument("--families", nargs="+", default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=600)
    args = ap.parse_args()
    set_dataset(args.dataset)

    families = args.families or sorted(p.stem for p in INPUT_DIR.glob("*.fa"))
    missing = [f for f in families if not (INPUT_DIR / f"{f}.fa").exists()]
    if missing:
        sys.exit(f"unknown families: {missing}")

    if not Path(GNU_TIME[0]).exists():
        sys.exit(f"{GNU_TIME[0]} not found (needed for peak-memory measurement)")
    RESULTS.mkdir(parents=True, exist_ok=True)
    write_versions()

    jobs = [(f, m) for f in families for m in args.methods
            if not (RESULTS / "alignments" / m / f"{f}.fa").exists()]
    n_total = len(families) * len(args.methods)
    print(f"{len(jobs)} runs to do ({n_total - len(jobs)} already done), "
          f"workers={args.workers}, timeout={args.timeout:.0f}s", flush=True)

    new_file = not RUNS_CSV.exists()
    counts, total_time = Counter(), defaultdict(float)
    with open(RUNS_CSV, "a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=RUNS_FIELDS)
        if new_file:
            writer.writeheader()
            fh.flush()
        bar = tqdm(total=len(jobs), mininterval=2, dynamic_ncols=True)

        def record(row, note):
            writer.writerow(row)
            fh.flush()
            counts[(row["method"], row["status"])] += 1
            total_time[row["method"]] += row["runtime_s"] if row["status"] == "ok" else 0
            if row["status"] != "ok":
                tqdm.write(f"[{row['status']}] {row['method']} {row['family']} "
                           f"rc={row['returncode']} t={row['runtime_s']}s {note}")
            bar.set_postfix_str(f"{row['method']} {row['family']}")
            bar.update()

        if args.workers == 1:
            for fam, method in jobs:
                record(*run_one(fam, method, args.timeout))
        else:
            with ThreadPoolExecutor(args.workers) as pool:
                futures = [pool.submit(run_one, f, m, args.timeout) for f, m in jobs]
                for fut in as_completed(futures):
                    record(*fut.result())
        bar.close()

    print("\nStatus counts (this invocation):")
    for method in args.methods:
        st = {s: c for (m, s), c in counts.items() if m == method}
        print(f"  {method:9s} {st}  total ok runtime {total_time[method]:.1f}s")


if __name__ == "__main__":
    main()
