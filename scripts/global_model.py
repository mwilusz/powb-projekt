import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--test-size", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--use-paper-formula", type=str, default="false")
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-json", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.input, sep="\t")
    train_df, test_df = train_test_split(df, test_size=args.test_size, random_state=args.seed)
    train_df = train_df.copy()
    test_df = test_df.copy()
    train_df["split"] = "train"
    test_df["split"] = "test"

    use_paper = args.use_paper_formula.lower() == "true"
    if use_paper:
        slope, intercept = 937.0, -335.0
    else:
        slope, intercept = np.polyfit(train_df["F_IVYWREL"], train_df["temp"], 1)

    train_df["pred_temp"] = slope * train_df["F_IVYWREL"] + intercept
    test_df["pred_temp"] = slope * test_df["F_IVYWREL"] + intercept

    out_df = pd.concat([train_df, test_df], ignore_index=True)
    out_df["abs_error"] = (out_df["pred_temp"] - out_df["temp"]).abs()

    test_only = out_df[out_df["split"] == "test"]
    rmse_test = float(np.sqrt(np.mean((test_only["temp"] - test_only["pred_temp"]) ** 2)))
    r_test = float(np.corrcoef(test_only["temp"], test_only["pred_temp"])[0, 1]) if len(test_only) > 1 else np.nan

    Path(args.out_tsv).parent.mkdir(parents=True, exist_ok=True)
    out_df[["acc_id", "split", "temp", "F_IVYWREL", "pred_temp", "abs_error"]].to_csv(args.out_tsv, sep="\t", index=False)

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_json, "w", encoding="utf-8") as f:
        json.dump({
            "slope": float(slope),
            "intercept": float(intercept),
            "test_RMSE_C": rmse_test,
            "test_R": r_test,
        }, f, indent=2)


if __name__ == "__main__":
    main()
