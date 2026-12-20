import argparse
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split

IVYWREL = set("IVYWREL")
CANONICAL = set("ACDEFGHIKLMNPQRSTVWY")


def parse_proteins(faa_path: Path):
    prot_id = None
    acc_id = None
    chunks = []
    with open(faa_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if prot_id is not None:
                    yield prot_id, acc_id, "".join(chunks)
                token = line[1:].strip().split()[0]
                prot_id = token
                acc_id = token.split("|", 1)[0]
                chunks = []
            else:
                chunks.append("".join(ch for ch in line.upper() if ch in CANONICAL))
        if prot_id is not None:
            yield prot_id, acc_id, "".join(chunks)


def load_rep_descriptions(rep_faa: Path) -> dict[str, str]:
    desc = {}
    with open(rep_faa, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                parts = line[1:].strip().split(None, 1)
                rep_id = parts[0]
                desc[rep_id] = parts[1] if len(parts) > 1 else rep_id
    return desc


def f_ivywrel_from_seqs(seqs: list[str]) -> float | None:
    tot = sum(len(s) for s in seqs)
    if tot == 0:
        return None
    iv = sum(sum(1 for ch in s if ch in IVYWREL) for s in seqs)
    return iv / tot


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--meta", required=True)
    parser.add_argument("--acc-col", default="acc_id")
    parser.add_argument("--temp-col", default="temp")
    parser.add_argument("--faa", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--rep-faa", required=True)
    parser.add_argument("--global-json", required=True)
    parser.add_argument("--test-size", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--min-species", type=int, default=8)
    parser.add_argument("--top-n", type=int, default=15)
    parser.add_argument("--use-paper-formula", type=str, default="false")
    parser.add_argument("--out-clustered", required=True)
    parser.add_argument("--out-influential", required=True)
    parser.add_argument("--out-proteins", required=True)
    args = parser.parse_args()

    df_meta = pd.read_csv(args.meta, sep="\t")
    df_meta[args.acc_col] = df_meta[args.acc_col].astype(str)
    temp_map = dict(zip(df_meta[args.acc_col], df_meta[args.temp_col].astype(float)))

    train_ids, test_ids = train_test_split(
        df_meta[args.acc_col].tolist(), test_size=args.test_size, random_state=args.seed
    )
    train_set, test_set = set(train_ids), set(test_ids)

    with open(args.global_json, "r", encoding="utf-8") as f:
        g_params = json.load(f)
    g_slope = float(g_params["slope"])
    g_intercept = float(g_params["intercept"])
    global_rmse = float(g_params["test_RMSE_C"])

    cluster_of = {}
    cluster_sizes = defaultdict(int)
    with open(args.clusters, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                rep, mem = parts[0].split()[0], parts[1].split()[0]
                cluster_of[mem] = rep
                cluster_sizes[rep] += 1

    rep_desc = load_rep_descriptions(Path(args.rep_faa))

    prot_rows = []
    cluster_acc_seqs = defaultdict(lambda: defaultdict(list))

    for prot_id, acc_id, seq in parse_proteins(Path(args.faa)):
        if not seq:
            continue
        iv = sum(1 for ch in seq if ch in IVYWREL)
        f_iv = iv / len(seq)
        pred_g = g_slope * f_iv + g_intercept
        true_t = temp_map.get(acc_id, np.nan)
        c_rep = cluster_of.get(prot_id, "UNCLUSTERED")

        prot_rows.append({
            "protein_id": prot_id,
            "acc_id": acc_id,
            "cluster_rep": c_rep,
            "length": len(seq),
            "F_IVYWREL": f_iv,
            "true_temp": true_t,
            "pred_temp_from_protein": pred_g,
        })

        if acc_id in temp_map and c_rep != "UNCLUSTERED":
            cluster_acc_seqs[c_rep][acc_id].append(seq)

    Path(args.out_proteins).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(prot_rows).to_csv(args.out_proteins, sep="\t", index=False)

    use_paper = args.use_paper_formula.lower() == "true"
    cluster_rows = []

    for c_rep, acc_dict in cluster_acc_seqs.items():
        F_tr, y_tr, F_te, y_te = [], [], [], []
        for acc, seqs in acc_dict.items():
            f_val = f_ivywrel_from_seqs(seqs)
            if f_val is None:
                continue
            if acc in train_set:
                F_tr.append(f_val)
                y_tr.append(temp_map[acc])
            elif acc in test_set:
                F_te.append(f_val)
                y_te.append(temp_map[acc])

        n_sp = len(F_tr) + len(F_te)
        if len(F_tr) < 2 or len(F_te) < 2 or n_sp < args.min_species:
            continue
        if not use_paper and np.std(F_tr) == 0:
            continue

        slope, intercept = (937.0, -335.0) if use_paper else np.polyfit(F_tr, y_tr, 1)
        pred_te = slope * np.array(F_te) + intercept
        rmse_te = float(np.sqrt(np.mean((np.array(y_te) - pred_te) ** 2)))
        r_te = float(np.corrcoef(y_te, pred_te)[0, 1]) if (np.std(y_te) > 0 and np.std(pred_te) > 0) else 0.0

        # Wpływ na przewidywanie temperatury: redukcja błędu względem modelu globalnego
        # oraz siła korelacji na teście
        error_reduction = global_rmse - rmse_te
        influence_score = error_reduction * max(r_te, 0.0)

        cluster_rows.append({
            "cluster_rep": c_rep,
            "description": rep_desc.get(c_rep, c_rep),
            "cluster_size_proteins": cluster_sizes[c_rep],
            "n_species_total": n_sp,
            "n_train_species": len(F_tr),
            "n_test_species": len(F_te),
            "mean_F_IVYWREL": float(np.mean(F_tr + F_te)),
            "test_R": r_te,
            "test_RMSE_C": rmse_te,
            "error_reduction_vs_global_C": error_reduction,
            "influence_score": influence_score,
        })

    df_c = pd.DataFrame(cluster_rows)
    if not df_c.empty:
        df_c = df_c.sort_values(by=["test_RMSE_C", "test_R"], ascending=[True, False])
    Path(args.out_clustered).parent.mkdir(parents=True, exist_ok=True)
    df_c.to_csv(args.out_clustered, sep="\t", index=False)

    df_inf = df_c.sort_values(by="influence_score", ascending=False).head(args.top_n) if not df_c.empty else df_c
    Path(args.out_influential).parent.mkdir(parents=True, exist_ok=True)
    df_inf.to_csv(args.out_influential, sep="\t", index=False)


if __name__ == "__main__":
    main()
