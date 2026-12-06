from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import os
import subprocess

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "sim_kallisto"
RUN.mkdir(exist_ok=True)
SIM = ROOT / "sim"
WORK = RUN / "kallisto_outputs"
WORK.mkdir(exist_ok=True)
KALLISTO = os.environ.get("ISOIR_KALLISTO", "kallisto")
INDEX = RUN / "augmented.idx"

def kallisto_quant(job):
    depth, seed = job
    sample = f"d{depth}_s{seed}"
    source = SIM / sample
    output = WORK / sample
    cmd = [
        str(KALLISTO), "quant", "-i", str(INDEX), "-o", str(output),
        "--fr-stranded", "-t", "2", str(source / "R1.fq"), str(source / "R2.fq"),
    ]
    (WORK / f"{sample}.command.json").write_text(json.dumps(cmd) + "\n")
    with (WORK / f"{sample}.log").open("w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    frame = pd.read_csv(output / "abundance.tsv", sep="\t").set_index("target_id")
    assert len(frame) == 384 and frame.index.is_unique
    return job, frame["tpm"]

def average_precision(truth, score):
    order = np.argsort(-score, kind="stable")
    endpoints = np.r_[np.flatnonzero(np.diff(score[order])) + 1, len(truth)]
    tp = np.cumsum(truth[order])[endpoints - 1]
    recall = tp / np.sum(truth)
    return float(np.dot(np.diff(np.r_[0, recall]), tp / endpoints))

def attribution(pairs):
    records = []
    methods = [
        ("IsoIR", "isoir_allocated"),
        ("Salmon augmented", "salmon_aug_ratio"),
        ("kallisto augmented", "kallisto_aug_ratio"),
        ("Spliced TPM only", "salmon_spliced_tpm"),
    ]
    detail = []
    for (depth, seed, gene), group in pairs.groupby(["depth", "seed", "gene"], sort=True):
        rows = group.set_index("arm")
        ref = rows.loc["A"]
        actual = ref["pattern"]
        assert actual in ("A", "B")
        other = "B" if actual == "A" else "A"
        a = rows.at[actual, "abundance"]
        b = rows.at[other, "abundance"]
        abundance_group = "higher" if a > b else "lower" if a < b else "equal"
        for method, column in methods:
            v1, v2 = rows.at["A", column], rows.at["B", column]
            prediction = "tie" if abs(v1-v2)<1e-8 else "A" if v1 > v2 else "B"
            state = "correct" if prediction == actual else "tie" if prediction == "tie" else "wrong"
            detail.append([depth, seed, gene, ref["geometry"], actual, abundance_group, method, prediction, state,
                           rows.at[actual, "true_retained_fragments"], v1, v2])
    table = pd.DataFrame(detail, columns=[
        "depth","seed","gene","geometry","truth","retaining_transcript_abundance",
        "method","prediction","outcome","true_retained_fragments","score_A","score_B",
    ])
    table.to_csv(RUN / "attribution_per_case.tsv", sep="\t", index=False)
    for (method, g), t in list(table.groupby(["method", "geometry"])) + [
        ((method, "all"), t) for method, t in table.groupby("method")
    ]:
        totals = t["outcome"].value_counts()
        correct, ties, wrong = (totals.get(x, 0) for x in ("correct", "tie", "wrong"))
        records.append((method, g, len(t), correct, ties, wrong, correct/len(t)))
    frame = pd.DataFrame(records, columns=["method","geometry","n","correct","ties","wrong","accuracy"])
    frame.to_csv(RUN / "attribution_summary.tsv", sep="\t", index=False)
    strata = table.groupby(["method","geometry","retaining_transcript_abundance","outcome"]).size().unstack(fill_value=0)
    strata.to_csv(RUN / "attribution_by_abundance.tsv", sep="\t")
    matched = table.pivot(index=["depth", "seed", "gene", "geometry"], columns="method", values="prediction")
    agrees = matched["IsoIR"] == matched["Spliced TPM only"]
    comparable = matched["IsoIR"] != "tie"
    diag = {
        "cases": len(agrees), "matches": int(agrees.sum()),
        "n_IsoIR_untied": int(comparable.sum()), "matches_when_IsoIR_untied": int(agrees[comparable].sum()),
        "matches_by_geometry": {str(k): int(v) for k,v in agrees.groupby("geometry").sum().items()},
    }
    (RUN / "tpm_diagnostic.json").write_text(json.dumps(diag, indent=2)+"\n")
def detection(data):
    methods = [
        ("IsoIR","isoir_allocated",1),("Salmon augmented","salmon_aug_ratio",.05),
        ("kallisto augmented","kallisto_aug_ratio",.05),
    ]
    records = []
    for (depth, seed), cohort in data.groupby(["depth","seed"]):
        for geometry, frame in [("all",cohort), *list(cohort.groupby("geometry"))]:
            truth = frame["true_retained_fragments"].to_numpy() > 0
            for method,column,cut in methods:
                score = frame[column].to_numpy()
                pred = score >= cut
                tp = np.sum(pred & truth)
                records.append((depth,seed,geometry,method,cut,len(frame),tp/np.sum(truth),
                    tp/np.sum(pred) if pred.any() else np.nan, average_precision(truth,score)))
    table=pd.DataFrame(records,columns=["depth","seed","geometry","method","threshold","n","sensitivity","precision","AP"])
    table.to_csv(RUN/"detection_per_run.tsv",sep="\t",index=False)
    table.groupby(["method","geometry"])[["sensitivity","precision","AP"]].mean().to_csv(RUN/"detection_summary.tsv",sep="\t")

def quantify():
    with (RUN / "index.log").open("w") as log:
        subprocess.run([str(KALLISTO),"index","-i",str(INDEX),str(SIM/"reference/augmented.fa")], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    raw = pd.read_csv(SIM/"benchmark_scores.tsv.gz", sep="\t")
    jobs = list(raw.groupby(["depth", "seed"]).groups)
    assert len(jobs) == 9
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = dict(pool.map(kallisto_quant, jobs))
    output = []
    for job, group in raw.groupby(["depth","seed"]):
        group = group.copy()
        quant = results[job]
        tpm_spliced = group["isoform"].map(quant).to_numpy()
        tpm_retained = (group["isoform"]+"_IR").map(quant).to_numpy()
        assert np.isfinite(tpm_spliced).all() and np.isfinite(tpm_retained).all()
        group["kallisto_aug_ratio"] = np.divide(tpm_retained, tpm_retained+tpm_spliced,
                                               out=np.zeros(len(group)),where=tpm_retained+tpm_spliced>0)
        output.append(group)
    return pd.concat(output, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description="Summarize detection and transcript attribution.")
    parser.add_argument("--score-table", type=Path, help="Tab-separated synthetic scores including kallisto")
    args = parser.parse_args()
    if args.score_table:
        expanded = pd.read_csv(args.score_table, sep="\t", float_precision="round_trip")
    else:
        expanded = quantify()
    pairs = expanded[expanded["pattern"].isin(("A","B"))]
    assert len(expanded)==1728 and len(pairs)==864
    attribution(pairs)
    detection(expanded)

if __name__=="__main__":
    main()
