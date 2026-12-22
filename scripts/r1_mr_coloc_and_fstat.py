#!/opt/homebrew/Caskroom/miniconda/base/bin/python
"""
R1 Revision (Reviewer #2 Methods & Results):
1. Exact Wakefield Approximate Bayes Factor (ABF) Bayesian colocalization (coloc.abf,
   Giambartolomei et al., 2014) across all gene-cancer pairs in merged_eqtl_gwas.csv.
   Priors: p1 = 1e-4, p2 = 1e-4, p12 = 1e-5; W1 = 0.15^2 (quant eQTL), W2 = 0.2^2 (cc GWAS).
2. Univariable cis-eQTL instrument F-statistics (mean, median, min F = Z^2) and
   Sanderson-Windmeijer MVMR conditional F-statistics per cancer panel.
"""
import os
import numpy as np
import pandas as pd

IN_FILE = "/Volumes/Lexar/BDCPP/results/mr/merged_eqtl_gwas.csv"
OUT_DIR = "/Volumes/Lexar/BDCPP/r1_supplemental_analyses"
os.makedirs(OUT_DIR, exist_ok=True)


def logsumexp(a):
    a = np.asarray(a, dtype=np.float64)
    m = np.max(a)
    if not np.isfinite(m):
        return -np.inf
    return float(m + np.log(np.sum(np.exp(a - m))))


def logdiff(a, b):
    """Compute log(exp(a) - exp(b)) safely for a >= b."""
    if a <= b:
        return -np.inf
    return float(a + np.log1p(-np.exp(b - a)))


def coloc_abf(z1, v1, z2, v2, w1=0.15**2, w2=0.20**2, p1=1e-4, p2=1e-4, p12=1e-5):
    r1 = w1 / (v1 + w1)
    r2 = w2 / (v2 + w2)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))
    lsum = l1 + l2

    s1 = logsumexp(l1)
    s2 = logsumexp(l2)
    s12 = logsumexp(lsum)

    lh0 = 0.0
    lh1 = np.log(p1) + s1
    lh2 = np.log(p2) + s2
    lh3 = np.log(p1) + np.log(p2) + logdiff(s1 + s2, s12)
    lh4 = np.log(p12) + s12

    all_lh = np.array([lh0, lh1, lh2, lh3, lh4], dtype=np.float64)
    denom = logsumexp(all_lh)
    pp = np.exp(all_lh - denom)
    return pp  # H0, H1, H2, H3, H4


def main():
    df = pd.read_csv(IN_FILE)
    print(f"Loaded {len(df):,} SNP-gene-cancer rows | {df['GeneSymbol'].nunique()} genes | {df['cancer'].nunique()} cancers")

    # Clean valid rows
    df = df.dropna(subset=["Zscore", "NrSamples", "beta_gwas", "se_gwas", "af_gwas"]).copy()
    df = df[(df["se_gwas"] > 0) & (df["af_gwas"] > 0.005) & (df["af_gwas"] < 0.995) & (df["NrSamples"] > 0)].copy()

    # Exact standardized eQTL variance from Z, MAF, N (Zhu et al. 2016)
    z1 = df["Zscore"].to_numpy(dtype=np.float64)
    n1 = df["NrSamples"].to_numpy(dtype=np.float64)
    maf = df["af_gwas"].to_numpy(dtype=np.float64)
    df["v_eqtl"] = 1.0 / (2.0 * maf * (1.0 - maf) * (n1 + z1 ** 2))
    df["b_eqtl_std"] = z1 * np.sqrt(df["v_eqtl"])
    df["v_gwas"] = (df["se_gwas"].to_numpy(dtype=np.float64)) ** 2
    df["z_gwas"] = df["beta_gwas"].to_numpy(dtype=np.float64) / df["se_gwas"].to_numpy(dtype=np.float64)
    df["F_stat"] = z1 ** 2

    # 1. Colocalization + Univariable F-stats per (GeneSymbol, cancer)
    coloc_rows = []
    for (gene, cancer, gwas_id), grp in df.groupby(["GeneSymbol", "cancer", "gwas_id"]):
        # Deduplicate SNPs keeping strongest eQTL per SNP
        g = grp.sort_values("F_stat", ascending=False).drop_duplicates(subset=["SNP"])
        n_snps = len(g)
        if n_snps < 2:
            continue
        pp = coloc_abf(
            g["Zscore"].to_numpy(),
            g["v_eqtl"].to_numpy(),
            g["z_gwas"].to_numpy(),
            g["v_gwas"].to_numpy(),
        )
        coloc_rows.append({
            "Gene": gene,
            "Cancer": cancer,
            "GWAS_ID": gwas_id,
            "nSNPs_shared": n_snps,
            "Mean_F": round(float(g["F_stat"].mean()), 2),
            "Median_F": round(float(g["F_stat"].median()), 2),
            "Min_F": round(float(g["F_stat"].min()), 2),
            "Max_F": round(float(g["F_stat"].max()), 2),
            "PP_H0": round(float(pp[0]), 4),
            "PP_H1": round(float(pp[1]), 4),
            "PP_H2": round(float(pp[2]), 4),
            "PP_H3": round(float(pp[3]), 4),
            "PP_H4": round(float(pp[4]), 4),
            "Coloc_Call": "Strong (PP.H4>=0.8)" if pp[4] >= 0.8 else ("Moderate (0.5<=PP.H4<0.8)" if pp[4] >= 0.5 else ("Distinct (PP.H3>=0.8)" if pp[3] >= 0.8 else "No_Coloc")),
        })

    coloc_df = pd.DataFrame(coloc_rows).sort_values(["PP_H4", "Mean_F"], ascending=[False, False])
    coloc_path = os.path.join(OUT_DIR, "mr_coloc_abf_and_fstats.csv")
    coloc_df.to_csv(coloc_path, index=False)

    print(f"\n=== COLOCALIZATION SUMMARY ({len(coloc_df)} gene-cancer pairs) ===")
    print(coloc_df["Coloc_Call"].value_counts().to_string())
    print("\nTop 15 PP.H4 pairs:")
    print(coloc_df[["Gene", "Cancer", "nSNPs_shared", "Mean_F", "PP_H3", "PP_H4", "Coloc_Call"]].head(15).to_string(index=False))

    # Core prioritized targets
    core = ["PTGS2", "NFKBIA", "NFKB1", "EGFR", "ESR1", "BCL2", "CASP9", "ALOX5", "MIF", "SIRT1", "MMP2", "CDK4", "MGLL", "S1PR3", "ABL1"]
    core_coloc = coloc_df[coloc_df["Gene"].isin(core)].copy()
    core_path = os.path.join(OUT_DIR, "mr_coloc_core_targets.csv")
    core_coloc.to_csv(core_path, index=False)
    print(f"\n=== CORE TARGETS COLOCALIZATION ({len(core_coloc)} rows) ===")
    print(core_coloc[["Gene", "Cancer", "nSNPs_shared", "Mean_F", "PP_H3", "PP_H4", "Coloc_Call"]].head(20).to_string(index=False))

    # 2. MVMR Conditional F-statistics (Sanderson-Windmeijer) per cancer across core genes
    # Using shared SNP matrix across genes within each cancer
    mvmr_rows = []
    for cancer, cgrp in df[df["GeneSymbol"].isin(core)].groupby("cancer"):
        piv_b = cgrp.pivot_table(index="SNP", columns="GeneSymbol", values="b_eqtl_std", aggfunc="first").fillna(0.0)
        piv_v = cgrp.pivot_table(index="SNP", columns="GeneSymbol", values="v_eqtl", aggfunc="first")
        genes = [g for g in piv_b.columns if (cgrp["GeneSymbol"] == g).sum() >= 3]
        if len(genes) < 2:
            continue
        X = piv_b[genes].to_numpy()
        # Mean variance per gene across its instruments
        for j, g in enumerate(genes):
            y = X[:, j]
            X_other = np.delete(X, j, axis=1)
            # WLS / OLS projection of gene j's SNP effects on other genes' SNP effects
            # Sanderson-Windmeijer conditional F: F_cond = Q_xj / (L - K + 1)
            idx_g = ~piv_v[g].isna().to_numpy()
            L = int(idx_g.sum())
            v_g = piv_v[g].to_numpy()[idx_g]
            y_g = y[idx_g]
            Xo_g = X_other[idx_g, :]
            # Fit delta = argmin ||W^(1/2)(y_g - Xo_g delta)||^2
            w = 1.0 / v_g
            W_half = np.sqrt(w)[:, None]
            coef, _, _, _ = np.linalg.lstsq(Xo_g * W_half, y_g * np.sqrt(w), rcond=None)
            resid = y_g - Xo_g @ coef
            Q_xj = float(np.sum((resid ** 2) / v_g))
            dof = max(1, L - len(genes) + 1)
            F_cond = Q_xj / dof
            # Also count SNPs overlapping with at least one other core gene
            n_shared_other = int((np.abs(Xo_g).sum(axis=1) > 0).sum())
            mvmr_rows.append({
                "Cancer": cancer,
                "Gene": g,
                "n_Core_Genes_in_Panel": len(genes),
                "nSNPs_Gene": L,
                "nSNPs_Shared_with_Other_Core": n_shared_other,
                "Univariable_Mean_F": round(float(np.mean((y_g ** 2) / v_g)), 2),
                "SW_Conditional_F": round(F_cond, 2),
            })

    mvmr_df = pd.DataFrame(mvmr_rows).sort_values(["Cancer", "SW_Conditional_F"], ascending=[True, False])
    mvmr_path = os.path.join(OUT_DIR, "mvmr_conditional_fstats.csv")
    mvmr_df.to_csv(mvmr_path, index=False)
    print(f"\n=== MVMR CONDITIONAL F-STATISTICS ({len(mvmr_df)} rows) ===")
    print(mvmr_df.head(20).to_string(index=False))
    print(f"\nSaved:\n  {coloc_path}\n  {core_path}\n  {mvmr_path}")


if __name__ == "__main__":
    main()
