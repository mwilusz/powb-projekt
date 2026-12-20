import argparse
from collections import Counter
from pathlib import Path
import pandas as pd

AMINO_ACIDS = list("ACDEFGHIKLMNPQRSTVWY")
CANONICAL = set(AMINO_ACIDS)
IVYWREL = set("IVYWREL")


def analyze_proteome(fasta_path: Path):
    counts = Counter()
    total_aa = 0
    n_proteins = 0

    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                n_proteins += 1
            else:
                for ch in line.upper():
                    if ch in CANONICAL:
                        counts[ch] += 1
                        total_aa += 1

    if total_aa == 0:
        raise ValueError(f"Brak kanonicznych aminokwasów w {fasta_path}")

    fracs = {aa: counts[aa] / total_aa for aa in AMINO_ACIDS}
    f_ivywrel = sum(fracs[aa] for aa in IVYWREL)
    return n_proteins, total_aa, f_ivywrel, fracs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--meta", required=True)
    parser.add_argument("--proteome-dir", required=True)
    parser.add_argument("--acc-col", default="acc_id")
    parser.add_argument("--temp-col", default="temp")
    parser.add_argument("--out-aa", required=True)
    parser.add_argument("--out-tagged-faa", required=True)
    args = parser.parse_args()

    df_meta = pd.read_csv(args.meta, sep="\t")
    p_dir = Path(args.proteome_dir)

    rows = []
    Path(args.out_tagged_faa).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_tagged_faa, "w", encoding="utf-8") as tagged_out:
        for _, r in df_meta.iterrows():
            acc_id = str(r[args.acc_col])
            temp = float(r[args.temp_col])
            faa_path = p_dir / f"{acc_id}.fasta"

            n_prot, tot_aa, f_iv, fracs = analyze_proteome(faa_path)
            rows.append({
                "acc_id": acc_id,
                "temp": temp,
                "n_proteins": n_prot,
                "total_aa": tot_aa,
                "F_IVYWREL": f_iv,
                **fracs,
            })

            with open(faa_path, "r", encoding="utf-8") as src:
                for line in src:
                    if line.startswith(">"):
                        tagged_out.write(f">{acc_id}|{line[1:].strip()}\n")
                    else:
                        tagged_out.write(line)

    Path(args.out_aa).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out_aa, sep="\t", index=False)


if __name__ == "__main__":
    main()
