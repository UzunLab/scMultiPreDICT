# Compute cost (for Supplementary Table S5) of every pipeline step of the 1,000-target runs from the Slurm accounting records: elapsed, user CPU and
# system CPU time, peak RAM, and allocated CPUs and GPUs of each job, assigned to its arm and population by the log path
# (TARGETS1000_2026-10-22/<arm>/logs/<population>/[new_models/]<step>[_<population>]_%j.log) of its submit line.
# Approach: genome bins when the config is a configs_bins/ config or the job was submitted with a genome_bins job of
# the same arm and context (one pipeline submission), peaks otherwise. The 100-gene SHAP-subset reruns (their log names
# the processed_shap_subset folder) are left out.
# A step that was run more than once (failure, rerun) keeps only its last submission that completed; array tasks of
# that submission are summed (time) or maxed (RAM).
# Outputs: tables/compute/targets1000_slurm_jobs.tsv   one row per completed job or array task
#          tables/compute/targets1000_slurm_steps.tsv  one row per approach, arm, context and step (the submission kept)
# Usage: python 06_compute_cost/01_slurm_jobs.py [start date, default 2026-10-22]

import csv
import os
import re
import subprocess
import sys
from collections import defaultdict

# Results root; output folder; run folder; pipeline steps in order; arm labels
RESULTS = os.environ["SCMP_RESULTS_ROOT"]
OUT_DIR = os.path.join(os.environ.get("SCMP_FIGURES_ROOT", os.path.join(RESULTS, "MANUSCRIPT_FIGURES")), "tables", "compute")
RUN_DIR = "TARGETS1000_2026-10-22"
STEPS = ["data_split", "metacell", "feature_extract", "genome_bins", "linear_models", "xgboost", "pytorch_export", "mlp", "resnet"]
ARM_LABELS = {"scRNA_only": "RNA only", "scATAC_only": "ATAC only", "scRNA_scATAC": "Combined"}
# sacct columns; log path pattern (arm, population, log name)
FIELDS = ["JobID", "JobIDRaw", "JobName", "State", "ElapsedRaw", "TotalCPU", "UserCPU", "SystemCPU", "MaxRSS", "AllocCPUS",
          "AllocTRES", "Submit", "SubmitLine"]
LOG_RE = re.compile(RUN_DIR + r"/(scRNA_only|scATAC_only|scRNA_scATAC)/logs/([^/ ]+)/(?:new_models/)?([^/ ]+?)_%[jAa]")


def seconds(t):
    """Slurm [D-]HH:MM:SS(.fff) or MM:SS.fff as seconds."""
    if not t:
        return 0.0
    # Optional day prefix, then up to three colon-separated fields (missing leading fields = 0)
    days = 0
    if "-" in t:
        d, t = t.split("-", 1)
        days = int(d)
    parts = [float(p) for p in t.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return days * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def mb(rss):
    """Slurm MaxRSS (K/M/G suffix) as MB."""
    if not rss:
        return 0.0
    # Suffix scale to MB; no suffix = bytes
    unit = rss[-1]
    scale = {"K": 1 / 1024, "M": 1.0, "G": 1024.0, "T": 1024.0 ** 2}
    return float(rss[:-1]) * scale[unit] if unit in scale else float(rss) / 1024 ** 2


def gpus(tres):
    """Number of GPUs in an AllocTRES string."""
    m = re.search(r"gres/gpu=(\d+)", tres or "")
    return int(m.group(1)) if m else 0


def is_shap_subset(submit_line, jid):
    """True when the job's log names the SHAP-subset features folder."""
    # Log path from --output, with %j, %A, %a filled in from the job id; False if absent or unreadable
    m = re.search(r"--output=(\S+)", submit_line)
    if not m:
        return False
    log = m.group(1).replace("%j", jid).replace("%A", jid.split("_")[0]).replace("%a", jid.split("_")[-1])
    try:
        with open(log, errors="ignore") as fh:
            return "processed_shap_subset" in fh.read()
    except OSError:
        return False


# Every job and job step of the user since the start date (sacct, tab-separated)
start = sys.argv[1] if len(sys.argv) > 1 else "2026-10-22"
out = subprocess.run(["sacct", "-u", os.environ["USER"], "-S", start, "-E", "now", "-n", "-P",
                      "--delimiter=\t", "-o", ",".join(FIELDS)], capture_output=True, text=True, check=True).stdout
# Allocation rows carry name, state and submit line; their .batch rows carry peak RAM
alloc, batch_rss = {}, {}
for line in out.splitlines():
    # Skip incomplete rows; other job steps (.extern, .0) ignored
    r = dict(zip(FIELDS, line.split("\t")))
    if len(r) < len(FIELDS):
        continue
    if r["JobID"].endswith(".batch"):
        batch_rss[r["JobID"][:-6]] = mb(r["MaxRSS"])
    elif "." not in r["JobID"]:
        alloc[r["JobID"]] = r

# Completed pipeline-step jobs of the 1,000-target runs, with their arm, population and step from the log path
jobs = []
for jid, r in alloc.items():
    # Only completed jobs whose log path matches the run
    m = LOG_RE.search(r["SubmitLine"])
    if not m or r["State"] != "COMPLETED":
        continue
    arm, context, name = m.groups()
    # Step = log name without the context suffix
    step = name[:-len(context) - 1] if name.endswith("_" + context) else name
    if step not in STEPS or is_shap_subset(r["SubmitLine"], jid):
        continue
    # Array task "123_4": submission = 123
    submission = jid.split("_")[0]
    # Bins: a configs_bins/ config, or the whole-lung bin rerun's config (configs_lung_bins_top200k/)
    is_bins = any(p in r["SubmitLine"] for p in ("/configs_bins/", "/configs_lung_bins_top200k/"))
    # One record per job: times in seconds, peak RAM from its .batch row, allocated CPUs and GPUs
    jobs.append({"Approach": "Bins" if is_bins else "Peaks",
                 "Arm": ARM_LABELS[arm], "Context": context, "Step": step, "Submission": submission, "JobID": jid,
                 "Submit": r["Submit"], "Elapsed_s": float(r["ElapsedRaw"] or 0), "User_CPU_s": seconds(r["UserCPU"]),
                 "System_CPU_s": seconds(r["SystemCPU"]), "Max_RSS_MB": batch_rss.get(jid, 0.0),
                 "CPUs": int(r["AllocCPUS"] or 0), "GPUs": gpus(r["AllocTRES"])})

# Jobs submitted in the same second as a genome_bins job of the same arm and context belong to the bins pipeline
bins_batches = {(j["Arm"], j["Context"], j["Submit"]) for j in jobs if j["Step"] == "genome_bins"}
for j in jobs:
    if (j["Arm"], j["Context"], j["Submit"]) in bins_batches:
        j["Approach"] = "Bins"

# Job table, sorted by approach, arm, context, step and submit time
os.makedirs(OUT_DIR, exist_ok=True)
with open(os.path.join(OUT_DIR, "targets1000_slurm_jobs.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(jobs[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(sorted(jobs, key=lambda j: (j["Approach"], j["Arm"], j["Context"], j["Step"], j["Submit"])))

# Last completed submission of each approach, arm, context and step
by_key = defaultdict(lambda: defaultdict(list))
for j in jobs:
    by_key[(j["Approach"], j["Arm"], j["Context"], j["Step"])][j["Submission"]].append(j)
steps = []
for (approach, arm, context, step), subs in by_key.items():
    # Latest submission; its tasks summed (time) or maxed (longest task, RAM, CPUs, GPUs)
    last = max(subs, key=lambda s: max(t["Submit"] for t in subs[s]))
    tasks = subs[last]
    steps.append({"Approach": approach, "Arm": arm, "Context": context, "Step": step, "Submission": last, "Tasks": len(tasks),
                  "Elapsed_s": sum(t["Elapsed_s"] for t in tasks), "Longest_task_s": max(t["Elapsed_s"] for t in tasks),
                  "User_CPU_s": sum(t["User_CPU_s"] for t in tasks), "System_CPU_s": sum(t["System_CPU_s"] for t in tasks),
                  "Max_RSS_MB": max(t["Max_RSS_MB"] for t in tasks), "CPUs": max(t["CPUs"] for t in tasks),
                  "GPUs": max(t["GPUs"] for t in tasks)})
# Step table, steps in pipeline order
with open(os.path.join(OUT_DIR, "targets1000_slurm_steps.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(steps[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(sorted(steps, key=lambda s: (s["Approach"], s["Arm"], s["Context"], STEPS.index(s["Step"]))))
print(f"{len(jobs)} completed jobs, {len(steps)} arm x context x step rows")
