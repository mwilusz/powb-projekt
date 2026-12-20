import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import ScalarFormatter


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--global-tsv", required=True)
    parser.add_argument("--global-json", required=True)
    parser.add_argument("--clustered-tsv", required=True)
    parser.add_argument("--influential-tsv", required=True)
    parser.add_argument("--out-global-plot", required=True)
    parser.add_argument("--out-clustered-plot", required=True)
    parser.add_argument("--out-clustering-plot", required=True)
    args = parser.parse_args()

    df_g = pd.read_csv(args.global_tsv, sep="\t")
    with open(args.global_json, "r", encoding="utf-8") as f:
        g_meta = json.load(f)
    df_c = pd.read_csv(args.clustered_tsv, sep="\t")
    df_inf = pd.read_csv(args.influential_tsv, sep="\t")

    # 1. Wykres dla całego proteomu dla organizmów o różnych temperaturach
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    for split_name, marker, color in [("train", "o", "#1f77b4"), ("test", "s", "#d62728")]:
        sub = df_g[df_g["split"] == split_name]
        ax.scatter(
            sub["temp"],
            sub["pred_temp"],
            c=color,
            marker=marker,
            alpha=0.8,
            label=f"{split_name} (n={len(sub)})",
        )

    if not df_g.empty:
        t_min, t_max = df_g["temp"].min(), df_g["temp"].max()
        ax.plot([t_min, t_max], [t_min, t_max], "k--", linewidth=1.1, label="Idealna zgodność (y = x)")

    ax.set_xlabel("Rzeczywista temperatura wzrostu (°C)")
    ax.set_ylabel("Przewidywana temperatura — model IVYWREL (°C)")
    ax.set_title(
        f"Cały proteom | test RMSE = {g_meta.get('test_RMSE_C', np.nan):.1f}°C, "
        f"test R = {g_meta.get('test_R', np.nan):.2f}"
    )
    ax.grid(True, alpha=0.25)
    ax.legend()
    Path(args.out_global_plot).parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(args.out_global_plot, dpi=200)
    plt.close(fig)

    # 2. Wykres modelu dla sklastrowanych przez mmseqs białek
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    if not df_c.empty:
        sc = ax.scatter(
            df_c["mean_F_IVYWREL"],
            df_c["test_RMSE_C"],
            c=df_c["test_R"],
            cmap="viridis",
            s=45,
            alpha=0.85,
            edgecolor="black",
            linewidth=0.4,
        )
        cbar = plt.colorbar(sc, ax=ax)
        cbar.set_label("Korelacja na zbiorze testowym (test_R)")
        if "test_RMSE_C" in g_meta and not np.isnan(g_meta["test_RMSE_C"]):
            ax.axhline(
                g_meta["test_RMSE_C"],
                color="#d62728",
                linestyle="--",
                linewidth=1.2,
                label="RMSE całego proteomu",
            )
            ax.legend()

    ax.set_xlabel("Średni udział IVYWREL w klastrze białkowym")
    ax.set_ylabel("Błąd RMSE modelu na klastrze (°C)")
    ax.set_title("Model IVYWREL dla sklastrowanych białek")
    ax.grid(True, alpha=0.25)
    Path(args.out_clustered_plot).parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(args.out_clustered_plot, dpi=200)
    plt.close(fig)

    # 3. Wykres klastrowania białek powiązany z wpływem na przewidywania temperatury
    fig, ax = plt.subplots(figsize=(8, 5.5))
    if not df_c.empty:
        vals = pd.to_numeric(df_c["influence_score"], errors="coerce").to_numpy(dtype=float)
        x_all = pd.to_numeric(df_c["cluster_size_proteins"], errors="coerce").to_numpy(dtype=float)
        y_all = pd.to_numeric(df_c["n_species_total"], errors="coerce").to_numpy(dtype=float)

        finite_abs = np.abs(vals[np.isfinite(vals)])
        if finite_abs.size > 0:
            vmax = min(9.0, float(np.nanpercentile(finite_abs, 95)))
            vmax = max(vmax, 1e-12)
        else:
            vmax = 9.0

        # Najpierw małe |influence_score|, na końcu największe — te wyjdą na wierzch
        order = np.argsort(np.where(np.isfinite(vals), np.abs(vals), -np.inf))
        x_sorted = x_all[order]
        y_sorted = y_all[order]
        vals_sorted = np.clip(vals[order], -vmax, vmax)

        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)

        sc3 = ax.scatter(
            x_sorted,
            y_sorted,
            c=vals_sorted,
            cmap="coolwarm",
            norm=norm,
            s=45,
            alpha=0.6,
            edgecolor="black",
            linewidth=0.4,
            zorder=2,
        )

        fmt = ScalarFormatter(useOffset=False)
        fmt.set_scientific(False)
        cbar3 = plt.colorbar(sc3, ax=ax)
        cbar3.mappable.set_clim(-vmax, vmax)
        cbar3.set_label("Wpływ grupy na przewidywanie temperatury (influence_score)")
        cbar3.ax.tick_params(labelsize=9)

        if not df_inf.empty:
            grouped = (
                df_inf.groupby(["cluster_size_proteins", "n_species_total"], as_index=False)
                .size()
            )

            for idx, row in grouped.iterrows():
                x = row["cluster_size_proteins"]
                y = row["n_species_total"]
                n_dup = int(row["size"])

                for k in range(min(n_dup, 3)):
                    ax.scatter(
                        [x],
                        [y],
                        facecolors="none",
                        edgecolors="#111111",
                        linewidths=1.4,
                        s=95 + k * 55,
                        zorder=5 + k,
                        label=f"Top {len(df_inf)} najbardziej wpływowych grup" if (idx == 0 and k == 0) else "_nolegend_",
                    )

                if n_dup > 1:
                    dx, dy = (-16,12)
                    ax.annotate(
                        f"x{n_dup}",
                        (x, y),
                        xytext=(dx, dy),
                        textcoords="offset points",
                        fontsize=6,
                        fontweight="bold",
                        color="black",
                        arrowprops=dict(
                            arrowstyle="-",
                            color="darkgrey",
                            lw=0.7,
                            patchA=None,
                            shrinkB=0,
                        )
                    )

            ax.legend()

    ax.set_xscale("log")
    ax.set_xlabel("Liczba białek w klastrze (skala log)")
    ax.set_ylabel("Liczba gatunków w klastrze")
    ax.set_title("Klastry białek a wpływ na przewidywanie temperatury")
    ax.grid(True, alpha=0.25)
    Path(args.out_clustering_plot).parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(args.out_clustering_plot, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
