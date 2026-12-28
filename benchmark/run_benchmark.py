#!/usr/bin/env python3
"""Time nf-core/ampliseq at two or more git refs on the same data, and check that results stay identical.

For every dataset and ref the pipeline runs once unmeasured (pulls containers, stores reference databases) and then
`--repeats` times measured, each from a clean work directory. Refs alternate within a repeat, and the order flips
between repeats, so that slow drift of the machine does not favour one of them. The first ref is the baseline.

    benchmark/run_benchmark.py --ref dev --ref reduce-idle-cpus --dataset tiny --repeats 3 --cpus 4 --memory 15.GB

Needs Python 3.9+, git, Nextflow and a container engine. See benchmark/README.md.
"""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SHEETS = "https://raw.githubusercontent.com/nf-core/test-datasets/ampliseq/samplesheets/"

# Public datasets, taken from the pipeline's own test profiles
DATASETS = {
    "tiny": {"profile": "test", "input": SHEETS + "Samplesheet_v3.tsv"},  # 4 samples
    "full": {"profile": "test_full", "input": SHEETS + "Samplesheet_full_v3.tsv"},  # 12 samples
}

TRACE_FIELDS = "task_id,hash,process,tag,name,status,exit,attempt,submit,start,complete,duration,realtime,cpus,memory,%cpu,peak_rss,rchar,wchar"

# Not compared: run reports, and formats that embed dates, UUIDs or paths
SKIP_DIRS = {"pipeline_info", "multiqc", "summary_report"}
SKIP_SUFFIXES = {".html", ".qza", ".qzv", ".zip", ".rds", ".parquet", ".pdf", ".svg", ".png", ".log"}


def sh(*cmd, cwd=REPO):
    return subprocess.run(cmd, cwd=cwd, check=True, text=True, capture_output=True).stdout.strip()


def resolve(ref):
    for candidate in (ref, f"origin/{ref}"):
        try:
            return sh("git", "rev-parse", "--verify", "--quiet", candidate + "^{commit}")
        except subprocess.CalledProcessError:
            continue
    sys.exit(f"error: git ref '{ref}' not found; fetch it first")


def checkout(sha, root):
    """A separate worktree per commit, so the refs never share a changing checkout."""
    path = root / "pipeline" / sha[:12]
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        sh("git", "worktree", "prune")
        sh("git", "worktree", "add", "--detach", str(path), sha)
    return path


def download(url, dest):
    if not dest.exists():
        print(f"  downloading {url}", flush=True)
        dest.parent.mkdir(parents=True, exist_ok=True)
        part = dest.with_name(dest.name + ".part")
        with urllib.request.urlopen(url) as response, open(part, "wb") as handle:
            shutil.copyfileobj(response, handle)
        part.rename(dest)
    return dest


def local_samplesheet(url, cache):
    """Download the reads once, so that network speed is not part of the timing."""
    sheet = download(url, cache / "sheets" / url.rsplit("/", 1)[1])
    rows = [line.split("\t") for line in sheet.read_text().splitlines() if line.strip()]
    for row in rows[1:]:
        for i, cell in enumerate(row):
            if cell.startswith("s3://"):
                bucket, key = cell[5:].split("/", 1)
                cell = f"https://{bucket}.s3.amazonaws.com/{key}"
            if cell.startswith("https://"):
                row[i] = str(download(cell, cache / "reads" / sheet.stem / cell.rsplit("/", 1)[1]))
    out = cache / "sheets" / f"local_{sheet.name}"
    out.write_text("".join("\t".join(row) + "\n" for row in rows))
    return out


def run_pipeline(args, pipeline, dataset, spec, run_dir, cache):
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    trace = run_dir / "trace.tsv"
    config = run_dir / "benchmark.config"
    config.write_text(
        f"process.resourceLimits = [cpus: {args.cpus}, memory: '{args.memory}', time: '{args.time}']\n"
        f"executor {{\n    name = 'local'\n    cpus = {args.cpus}\n    memory = '{args.memory}'\n}}\n"
        "trace {\n    enabled = true\n    raw = true\n    overwrite = true\n"
        f"    file = '{trace}'\n    fields = '{TRACE_FIELDS}'\n}}\n"
    )
    results = run_dir / "results"
    cmd = ["nextflow", "-log", str(run_dir / "nextflow.log"), "run", str(pipeline), "-ansi-log", "false"]
    cmd += ["-profile", ",".join(p for p in (spec.get("profile"), args.engine) if p)]
    cmd += ["-c", str(config), "-work-dir", str(run_dir / "work"), "--outdir", str(results)]
    cmd += ["--ref_taxonomy_storage", str(cache / "ref_taxonomy")]
    if spec.get("input"):
        cmd += ["--input", str(spec["input"])]
    if spec.get("params_file"):
        cmd += ["-params-file", str(spec["params_file"])]
    start = time.monotonic()
    with open(run_dir / "stdout.log", "w") as log:
        code = subprocess.run(cmd, cwd=run_dir, stdout=log, stderr=subprocess.STDOUT).returncode
    wall = time.monotonic() - start
    if code:
        print((run_dir / "stdout.log").read_text()[-4000:], file=sys.stderr)
        sys.exit(f"error: pipeline failed on dataset '{dataset}', see {run_dir}")
    if not args.keep_work:
        shutil.rmtree(run_dir / "work", ignore_errors=True)
    return wall, trace, results


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def read_trace(path):
    """Raw traces give times in milliseconds and memory in bytes."""
    with open(path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        sys.exit(f"error: empty trace {path}")
    # Local time shifts and cached rows are not expected here: every run starts from a clean work directory
    span = (max(number(r["complete"]) for r in rows) - min(number(r["submit"]) for r in rows)) / 1000
    processes = defaultdict(lambda: {"tasks": 0, "realtime_s": 0.0, "cpu_requested_s": 0.0, "cpu_used_s": 0.0, "peak_rss_gb": 0.0})
    for row in rows:
        p = processes[row["process"].rsplit(":", 1)[-1]]
        realtime = number(row["realtime"]) / 1000
        p["tasks"] += 1
        p["realtime_s"] += realtime
        p["cpu_requested_s"] += realtime * number(row["cpus"])
        p["cpu_used_s"] += realtime * number(row["%cpu"]) / 100
        p["peak_rss_gb"] = max(p["peak_rss_gb"], number(row["peak_rss"]) / 1024**3)
    return span, dict(processes)


def digest(path):
    # Gzip headers hold a timestamp, so compare what is inside
    opener = gzip.open if path.suffix == ".gz" else open
    sha = hashlib.sha256()
    with opener(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def result_digests(results):
    digests = {}
    for path in sorted(results.rglob("*")):
        rel = path.relative_to(results)
        if path.is_file() and not SKIP_DIRS & set(rel.parts) and path.suffix.lower() not in SKIP_SUFFIXES:
            digests[str(rel)] = digest(path)
    return digests


def compare(baseline_runs, other_runs):
    """Files that already vary between baseline runs cannot show an effect of the change, so list them apart."""
    names = set().union(*baseline_runs, *other_runs)
    same, unstable, different = [], [], []
    for name in sorted(names):
        base = {run.get(name) for run in baseline_runs}
        other = {run.get(name) for run in other_runs}
        if len(base) > 1:
            unstable.append(name)
        elif base == other:
            same.append(name)
        else:
            different.append(name)
    return same, unstable, different


def median_processes(runs):
    """Median over the repeats of one ref, per process."""
    merged = {}
    for name in sorted(set().union(*(run["processes"] for run in runs))):
        found = [run["processes"][name] for run in runs if name in run["processes"]]
        merged[name] = {key: statistics.median(p[key] for p in found) for key in found[0]}
    return merged


def write_summary(out, meta, runs, comparisons):
    with open(out / "runs.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["dataset", "ref", "repeat", "wall_s", "tasks_span_s", "cpu_requested_h", "cpu_used_h"])
        for r in runs:
            requested, used = (sum(p[k] for p in r["processes"].values()) / 3600 for k in ("cpu_requested_s", "cpu_used_s"))
            writer.writerow([r["dataset"], r["ref"], r["repeat"], f"{r['wall_s']:.1f}", f"{r['span_s']:.1f}", f"{requested:.3f}", f"{used:.3f}"])

    refs = list(meta["refs"])
    lines = ["# ampliseq benchmark", ""]
    lines += [f"- {name}: `{sha}`" for name, sha in meta["refs"].items()]
    lines += [f"- Machine: {meta['machine']}, limited to {meta['cpus']} CPUs and {meta['memory']}", f"- {meta['nextflow']}, {meta['engine']}, {meta['repeats']} measured repeats", ""]
    proc_rows = []
    for dataset in meta["datasets"]:
        lines += [f"## {dataset}", "", "| Ref | Median wall time (s) | Range (s) | Against baseline | CPU-hours requested | CPU-hours used |", "| --- | --- | --- | --- | --- | --- |"]
        merged = {}
        base_wall = None
        for ref in refs:
            mine = [r for r in runs if r["dataset"] == dataset and r["ref"] == ref]
            walls = [r["wall_s"] for r in mine]
            wall = statistics.median(walls)
            base_wall = base_wall or wall
            merged[ref] = median_processes(mine)
            requested, used = (sum(p[k] for p in merged[ref].values()) / 3600 for k in ("cpu_requested_s", "cpu_used_s"))
            lines.append(f"| {ref} | {wall:.0f} | {min(walls):.0f} to {max(walls):.0f} | {100 * (wall / base_wall - 1):+.1f}% | {requested:.2f} | {used:.2f} |")
            for name, p in merged[ref].items():
                proc_rows.append([dataset, ref, name, f"{p['tasks']:.0f}"] + [f"{p[k]:.2f}" for k in ("realtime_s", "cpu_requested_s", "cpu_used_s", "peak_rss_gb")])
        lines += ["", "Slowest processes in the baseline, summed over their tasks:", "", "| Process | Tasks | " + " | ".join(f"{r} (s)" for r in refs) + " |", "| --- | --- |" + " --- |" * len(refs)]
        slowest = sorted(merged[refs[0]].items(), key=lambda item: -item[1]["realtime_s"])[:15]
        for name, p in slowest:
            cells = [f"{merged[r][name]['realtime_s']:.0f}" if name in merged[r] else "-" for r in refs]
            lines.append(f"| {name} | {p['tasks']:.0f} | " + " | ".join(cells) + " |")
        lines.append("")
        for ref, (same, unstable, different) in comparisons[dataset].items():
            verdict = "Results identical" if not different else "**Results differ**"
            lines.append(f"{verdict} between {refs[0]} and {ref}: {len(same)} files the same, {len(different)} different, {len(unstable)} not comparable because they vary between baseline runs.")
            lines += [f"- different: `{name}`" for name in different[:50]]
            lines += [f"- varies in baseline: `{name}`" for name in unstable[:50]]
            lines.append("")
    (out / "summary.md").write_text("\n".join(lines))
    with open(out / "processes.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["dataset", "ref", "process", "tasks", "realtime_s", "cpu_requested_s", "cpu_used_s", "peak_rss_gb"])
        writer.writerows(proc_rows)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ref", action="append", required=True, help="git ref to time; repeat it, baseline first")
    parser.add_argument("--dataset", action="append", required=True, help=f"{', '.join(DATASETS)}, or NAME=params.yaml for your own data")
    parser.add_argument("--repeats", type=int, default=3, help="measured runs per ref and dataset (default: 3)")
    parser.add_argument("--engine", default="docker", help="Nextflow container profile (default: docker)")
    parser.add_argument("--cpus", type=int, default=os.cpu_count(), help="CPUs the run may use (default: all)")
    parser.add_argument("--memory", default="15.GB", help="memory the run may use (default: 15.GB)")
    parser.add_argument("--time", default="48.h", help="time limit per task (default: 48.h)")
    parser.add_argument("--outdir", type=Path, default=Path("benchmark_results"), help="output directory")
    parser.add_argument("--keep-work", action="store_true", help="keep the Nextflow work directories")
    args = parser.parse_args()
    if len(set(args.ref)) != len(args.ref):
        parser.error("each --ref can be given once")
    if args.repeats < 1:
        parser.error("--repeats must be at least 1")
    return args


def main():
    args = parse_args()
    out = args.outdir.resolve()
    cache = out / "cache"
    datasets = {}
    for item in args.dataset:
        name, _, params_file = item.partition("=")
        if params_file:
            datasets[name] = {"params_file": Path(params_file).resolve(strict=True)}
        elif name in DATASETS:
            datasets[name] = {**DATASETS[name], "input": local_samplesheet(DATASETS[name]["input"], cache)}
        else:
            sys.exit(f"error: unknown dataset '{name}'; use {', '.join(DATASETS)} or NAME=params.yaml")

    shas = {ref: resolve(ref) for ref in args.ref}
    pipelines = {ref: checkout(sha, out) for ref, sha in shas.items()}
    version = next((l.strip() for l in sh("nextflow", "-version").splitlines() if "version" in l), "unknown")
    meta = {
        "refs": shas,
        "datasets": list(datasets),
        "repeats": args.repeats,
        "cpus": args.cpus,
        "memory": args.memory,
        "engine": args.engine,
        "nextflow": f"Nextflow {version}",
        "machine": f"{platform.machine()}, {os.cpu_count()} CPUs, {platform.system()} {platform.release()}",
    }
    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")

    runs, comparisons = [], {}
    for dataset, spec in datasets.items():
        digests = defaultdict(list)
        for repeat in range(args.repeats + 1):  # repeat 0 is the unmeasured warm-up
            order = args.ref if repeat % 2 else args.ref[::-1]
            for ref in order:
                label = "warm-up" if repeat == 0 else f"repeat {repeat}/{args.repeats}"
                print(f"{dataset}, {ref}, {label}", flush=True)
                run_dir = out / "runs" / dataset / shas[ref][:12] / f"repeat{repeat}"
                wall, trace, results = run_pipeline(args, pipelines[ref], dataset, spec, run_dir, cache)
                digests[ref].append(result_digests(results))
                if repeat:
                    span, processes = read_trace(trace)
                    runs.append({"dataset": dataset, "ref": ref, "repeat": repeat, "wall_s": wall, "span_s": span, "processes": processes})
                    print(f"  {wall:.0f} s", flush=True)
        comparisons[dataset] = {ref: compare(digests[args.ref[0]], digests[ref]) for ref in args.ref[1:]}

    write_summary(out, meta, runs, comparisons)
    print((out / "summary.md").read_text())
    if any(different for per_ref in comparisons.values() for _, _, different in per_ref.values()):
        sys.exit("error: results differ from the baseline")


if __name__ == "__main__":
    main()
