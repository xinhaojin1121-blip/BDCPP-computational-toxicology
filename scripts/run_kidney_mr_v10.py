#!/usr/bin/env python3
"""
Kidney-Outcome Two-Sample MR + ABF Colocalization (Editor #15, rerun)
Exposures : GTEx v10 Kidney_Cortex & Whole_Blood cis-eQTLs
            (CA9, CA12 + 12 core prioritized BDCPP targets)
Outcomes  : currently available kidney GWAS on IEU OpenGWAS
            eGFR  ebi-a-GCST90103634  Stanzick 2021
            CKD   ieu-a-1102          Pattaro 2015
            UACR  ieu-a-1107          Teumer 2015
HTTP is done with curl because local urllib is intercepted by a system proxy.
"""
import csv, json, math, os, subprocess, tempfile, time

GENES = [
    "CA9", "CA12",
    "PTGS2", "NFKBIA", "NFKB1", "EGFR", "ESR1", "BCL2",
    "CASP9", "ALOX5", "MIF", "SIRT1", "S1PR3", "ABL1"
]
TISSUES = ["Kidney_Cortex", "Whole_Blood"]
CANDIDATE_GWAS = [
    ("eGFR", "ebi-a-GCST90103634"),
    ("CKD",  "ieu-a-1102"),
    ("UACR", "ieu-a-1107"),
]

TOKEN_PATHS = [
    "/Volumes/Lexar/BDCPP/opengwas_token.txt",
    "/root/bdcpp_r1_mr/opengwas_token.txt",
    "opengwas_token.txt",
]
TOKEN = None
for tp in TOKEN_PATHS:
    if os.path.exists(tp):
        TOKEN = open(tp).read().strip()
        print(f"[INFO] Loaded OpenGWAS token from {tp} (len={len(TOKEN)})")
        break
if not TOKEN:
    raise SystemExit("ERROR: opengwas_token.txt not found!")

OUT_DIR = "/Volumes/Lexar/BDCPP/r1_supplemental_analyses"
if not os.path.isdir(OUT_DIR):
    OUT_DIR = "."

CACHE_DIR = os.path.join(OUT_DIR, "kidney_mr_cache")
os.makedirs(CACHE_DIR, exist_ok=True)


def norm_ppf(p):
    if p <= 0.0:
        return -38.0
    if p >= 1.0:
        return 38.0
    a = [-3.969683028665376e+01,  2.209460984245205e+02, -2.759285104469687e+02,
          1.383577518672690e+02, -3.066479806614716e+01,  2.506628277459239e+00]
    b = [-5.447609879822406e+01,  1.615858368580409e+02, -1.556989798598866e+02,
          6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00,  4.374664141464968e+00,  2.938163982698783e+00]
    d = [ 7.784695709041462e-03,  3.224671290700398e-01,  2.445134137142996e+00,
          3.754408661907416e+00]
    pl, ph = 0.02425, 1.0 - 0.02425
    if p < pl:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
               ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)
    elif p <= ph:
        q = p - 0.5
        r = q * q
        return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / \
               (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0)
    else:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
                ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)


def p_from_z(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def curl_json(url, payload=None, headers=None, timeout=60, tries=6):
    last = None
    for i in range(1, tries + 1):
        cmd = ["curl", "-sS", "--max-time", str(timeout), "-w", "\nHTTPSTATUS:%{http_code}"]
        hdrs = {"User-Agent": "Mozilla/5.0", "Accept": "application/json"}
        if headers:
            hdrs.update(headers)
        for k, v in hdrs.items():
            cmd.extend(["-H", f"{k}: {v}"])
        tmp_path = None
        try:
            if payload is not None:
                fd, tmp_path = tempfile.mkstemp(prefix="og_", suffix=".json")
                os.close(fd)
                with open(tmp_path, "w") as f:
                    json.dump(payload, f)
                cmd.extend(["-H", "Content-Type: application/json", "--data-binary", f"@{tmp_path}"])
            cmd.append(url)
            p = subprocess.run(cmd, capture_output=True, text=True)
            if p.returncode != 0:
                raise RuntimeError(p.stderr.strip() or f"curl exit {p.returncode}")
            body, _, status = p.stdout.rpartition("\nHTTPSTATUS:")
            if status != "200":
                err = RuntimeError(f"HTTP {status}: {body[:240]}")
                err.http_status = status
                raise err
            return json.loads(body)
        except Exception as e:
            last = e
            status = getattr(e, "http_status", None)
            if status and status.startswith("4") and status != "429":
                raise
            print(f"  retry {i}/{tries}: {e}")
            time.sleep(min(8, 1.5 * i))
        finally:
            if tmp_path and os.path.exists(tmp_path):
                os.remove(tmp_path)
    raise RuntimeError(f"request failed after {tries} tries: {last}")


def parse_eqtl_item(item):
    rsid = item.get("snpId")
    vid = item.get("variantId", "")
    nes = item.get("nes")
    pval = item.get("pValue")
    if not rsid or not str(rsid).startswith("rs") or nes is None or pval is None:
        return None
    parts = str(vid).split("_")
    if len(parts) < 4:
        return None
    chrom, pos, ref, alt = parts[0], int(parts[1]), parts[2].upper(), parts[3].upper()
    if len(ref) != 1 or len(alt) != 1:
        return None
    z = abs(norm_ppf(max(float(pval) / 2.0, 1e-300)))
    se = abs(float(nes)) / z if z > 0 else None
    if not se or se <= 0:
        return None
    fstat = (float(nes) / se) ** 2
    return {
        "rsid": rsid, "chr": chrom, "pos": pos,
        "ea": alt, "nea": ref, "beta": float(nes),
        "se": float(se), "pval": float(pval), "fstat": float(fstat)
    }


print("\n=== Step 1: Querying GTEx v10 gene IDs & cis-eQTLs ===")
qs = "&".join(f"geneId={g}" for g in GENES)
g_res = curl_json(
    f"https://gtexportal.org/api/v2/reference/gene?{qs}&gencodeVersion=v39&genomeBuild=GRCh38%2Fhg38"
)
gmap = {x["geneSymbol"]: x["gencodeId"] for x in g_res.get("data", [])}
print(f"Resolved {len(gmap)}/{len(GENES)} genes: {sorted(gmap.keys())}")

eqtl_by_tg = {}
all_rsids = set()
coverage_rows = []

for tissue in TISSUES:
    for gene in GENES:
        gid = gmap.get(gene)
        if not gid:
            coverage_rows.append({"Tissue": tissue, "Gene": gene, "n_sig": 0, "n_rs": 0, "note": "gene_unresolved"})
            continue
        rows = []
        page = 0
        total = None
        while True:
            url = (
                "https://gtexportal.org/api/v2/association/singleTissueEqtl"
                f"?gencodeId={gid}&tissueSiteDetailId={tissue}&datasetId=gtex_v10"
                f"&itemsPerPage=1000&page={page}"
            )
            res = curl_json(url)
            data = res.get("data", [])
            paging = res.get("paging_info") or {}
            if total is None:
                total = paging.get("totalNumberOfItems", len(data))
            for item in data:
                parsed = parse_eqtl_item(item)
                if parsed:
                    rows.append(parsed)
                    all_rsids.add(parsed["rsid"])
            n_pages = paging.get("numberOfPages") or 0
            page += 1
            if page >= n_pages or not data:
                break
            time.sleep(0.1)
        eqtl_by_tg[(tissue, gene)] = rows
        coverage_rows.append({
            "Tissue": tissue, "Gene": gene, "n_sig": total if total is not None else len(rows),
            "n_rs": len(rows), "note": "ok" if rows else "no_significant_cis_eqtl"
        })
        print(f"  {tissue:14s} | {gene:7s} | {len(rows):4d} usable rs cis-eQTLs (API total={total})")
        time.sleep(0.08)

print(f"\nTotal unique cis-eQTL rsIDs across all tissues/genes: {len(all_rsids)}")

cov_path = os.path.join(OUT_DIR, "kidney_mr_eqtl_coverage.csv")
with open(cov_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["Tissue", "Gene", "n_sig", "n_rs", "note"])
    w.writeheader()
    w.writerows(coverage_rows)
print(f"[INFO] Wrote coverage -> {cov_path}")

print("\n=== Step 2: Querying IEU OpenGWAS Kidney Outcomes ===")
og_headers = {"Authorization": f"Bearer {TOKEN}"}
cand_ids = [gid for _, gid in CANDIDATE_GWAS]
gwas_info = curl_json("https://api.opengwas.io/api/gwasinfo", payload={"id": cand_ids}, headers=og_headers)
valid_gwas = {}
for x in gwas_info:
    gid = x["id"]
    valid_gwas[gid] = x
    print(f"  {gid:22s} | {x.get('trait')} | N={x.get('sample_size')} | {x.get('population')} | {x.get('author')} {x.get('year')}")

missing = [gid for gid in cand_ids if gid not in valid_gwas]
if missing:
    raise SystemExit(f"ERROR: missing GWAS IDs on OpenGWAS: {missing}")

rsid_list = sorted(all_rsids)
gwas_assoc = {}
valid_ids = list(valid_gwas.keys())

if not rsid_list:
    raise SystemExit("ERROR: no cis-eQTL rsIDs retrieved")

# OpenGWAS currently requires N(id) * N(variant) <= 64
BATCH = 64
n_batch = 0
for gid in valid_ids:
    for i in range(0, len(rsid_list), BATCH):
        batch = rsid_list[i:i+BATCH]
        res = curl_json(
            "https://api.opengwas.io/api/associations",
            payload={"variant": batch, "id": [gid]},
            headers=og_headers,
            timeout=90,
        )
        if not isinstance(res, list):
            raise RuntimeError(f"unexpected associations payload: {str(res)[:240]}")
        for row in res:
            gwas_assoc[(row["id"], row["rsid"])] = row
        n_batch += 1
        if n_batch == 1 or n_batch % 10 == 0 or i + BATCH >= len(rsid_list):
            print(f"  {gid}: variants {min(i+BATCH, len(rsid_list))}/{len(rsid_list)}, "
                  f"batch rows={len(res)}, stored={len(gwas_assoc)}")
        time.sleep(0.12)

print(f"Association rows stored: {len(gwas_assoc)}")


def is_palindromic(a1, a2):
    return {a1, a2} in ({"A", "T"}, {"C", "G"})


def log_abf(beta, se, W=0.04):
    v = se * se
    r = W / (W + v)
    z = beta / se
    return 0.5 * (math.log(1.0 - r) + r * z * z)


def logsumexp(vals):
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def coloc_abf(pairs, p1=1e-4, p2=1e-4, p12=1e-5):
    if len(pairs) < 2:
        return len(pairs), None
    l1 = [log_abf(x["bx"], x["sex"]) for x in pairs]
    l2 = [log_abf(x["by"], x["sey"]) for x in pairs]
    lsum = [a + b for a, b in zip(l1, l2)]
    lh0 = 0.0
    lh1 = math.log(p1) + logsumexp(l1)
    lh2 = math.log(p2) + logsumexp(l2)
    s1, s2 = logsumexp(l1), logsumexp(l2)
    tot12 = s1 + s2
    same = logsumexp(lsum)
    diff = math.log(max(math.exp(tot12 - max(tot12, same)) - math.exp(same - max(tot12, same)), 1e-300)) + max(tot12, same)
    lh3 = math.log(p1) + math.log(p2) + diff
    lh4 = math.log(p12) + same
    denom = logsumexp([lh0, lh1, lh2, lh3, lh4])
    return len(pairs), math.exp(lh4 - denom)


print("\n=== Step 3: Running Harmonized MR & Colocalization ===")
summary_rows = []
inst_rows = []
label_map = {gid: lbl for lbl, gid in CANDIDATE_GWAS}

for tissue in TISSUES:
    for gene in GENES:
        eqtls = eqtl_by_tg.get((tissue, gene), [])
        if not eqtls:
            continue
        for gid in valid_ids:
            shared = []
            for e in eqtls:
                o = gwas_assoc.get((gid, e["rsid"]))
                if not o or o.get("beta") is None or o.get("se") is None or float(o["se"]) <= 0:
                    continue
                oea, onea = str(o["ea"]).upper(), str(o["nea"]).upper()
                obeta, ose = float(o["beta"]), float(o["se"])
                eaf = o.get("eaf")
                if is_palindromic(e["ea"], e["nea"]) and eaf is not None and 0.42 <= float(eaf) <= 0.58:
                    continue
                if e["ea"] == oea and e["nea"] == onea:
                    by = obeta
                elif e["ea"] == onea and e["nea"] == oea:
                    by = -obeta
                else:
                    continue
                shared.append({
                    "rsid": e["rsid"], "chr": e["chr"], "pos": e["pos"],
                    "ea": e["ea"], "nea": e["nea"],
                    "bx": e["beta"], "sex": e["se"], "px": e["pval"], "fstat": e["fstat"],
                    "by": by, "sey": ose, "py": float(o.get("p", 1.0))
                })
            if not shared:
                print(f"  skip {tissue} {gene} {label_map.get(gid, gid)}: no harmonized SNPs")
                continue

            coloc_n, pp_h4 = coloc_abf(shared)

            cand = sorted([s for s in shared if s["fstat"] >= 10.0], key=lambda x: x["px"])
            clumped = []
            for s in cand:
                if all(abs(s["pos"] - c["pos"]) >= 500_000 for c in clumped):
                    clumped.append(s)
            if not clumped:
                print(f"  skip {tissue} {gene} {label_map.get(gid, gid)}: no instruments after F/clump")
                continue

            for c in clumped:
                inst_rows.append({
                    "Tissue": tissue, "Gene": gene, "Outcome": label_map.get(gid, gid),
                    "GWAS_ID": gid, **c
                })

            n = len(clumped)
            mean_f = sum(c["fstat"] for c in clumped) / n
            if n == 1:
                c = clumped[0]
                b = c["by"] / c["bx"]
                se = c["sey"] / abs(c["bx"])
                method = "Wald_ratio"
            else:
                ratios = [c["by"] / c["bx"] for c in clumped]
                ws = [(c["bx"] ** 2) / (c["sey"] ** 2) for c in clumped]
                b = sum(w * r for w, r in zip(ws, ratios)) / sum(ws)
                se_fe = math.sqrt(1.0 / sum(ws))
                q_stat = sum(w * (r - b) ** 2 for w, r in zip(ws, ratios))
                phi = max(1.0, q_stat / (n - 1))
                se = se_fe * math.sqrt(phi)
                method = "IVW"

            pval = p_from_z(b / se)
            summary_rows.append({
                "Tissue": tissue, "Gene": gene, "Outcome": label_map.get(gid, gid),
                "GWAS_ID": gid, "nSNPs": n, "Method": method,
                "Beta": round(b, 5), "SE": round(se, 5),
                "CI95_Low": round(b - 1.96 * se, 5), "CI95_High": round(b + 1.96 * se, 5),
                "Pval": pval, "Mean_F": round(mean_f, 2),
                "Coloc_nSNPs": coloc_n,
                "Coloc_PP_H4": round(pp_h4, 4) if pp_h4 is not None else ""
            })

m = len(summary_rows)
if m:
    order = sorted(range(m), key=lambda i: summary_rows[i]["Pval"])
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        idx = order[rank_idx]
        q = min(prev, summary_rows[idx]["Pval"] * m / (rank_idx + 1))
        summary_rows[idx]["FDR_q"] = round(q, 5)
        summary_rows[idx]["Pval"] = f"{summary_rows[idx]['Pval']:.4g}"
        prev = q

out_sum = os.path.join(OUT_DIR, "kidney_mr_results.csv")
out_ins = os.path.join(OUT_DIR, "kidney_mr_instruments.csv")
sum_fields = [
    "Tissue", "Gene", "Outcome", "GWAS_ID", "nSNPs", "Method",
    "Beta", "SE", "CI95_Low", "CI95_High", "Pval", "Mean_F",
    "Coloc_nSNPs", "Coloc_PP_H4", "FDR_q"
]
ins_fields = [
    "Tissue", "Gene", "Outcome", "GWAS_ID", "rsid", "chr", "pos",
    "ea", "nea", "bx", "sex", "px", "fstat", "by", "sey", "py"
]
with open(out_sum, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=sum_fields)
    w.writeheader()
    w.writerows(summary_rows)
with open(out_ins, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=ins_fields)
    w.writeheader()
    w.writerows(inst_rows)

print(f"\n[DONE] Saved {len(summary_rows)} MR tests -> {out_sum}")
print(f"[DONE] Saved {len(inst_rows)} instruments -> {out_ins}")
print("\n=== Top Results (Kidney_Cortex + all P < 0.05) ===")
for r in summary_rows:
    pshow = float(r["Pval"])
    if r["Tissue"] == "Kidney_Cortex" or pshow < 0.05:
        print(f"  {r['Tissue']:13s} | {r['Gene']:6s} | {r['Outcome']:12s} | n={r['nSNPs']} | "
              f"beta={r['Beta']:+.4f} (SE={r['SE']:.4f}) | P={r['Pval']} | q={r['FDR_q']} | PP.H4={r['Coloc_PP_H4']}")
