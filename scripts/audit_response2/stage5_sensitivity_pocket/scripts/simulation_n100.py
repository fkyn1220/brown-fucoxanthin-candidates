#!/usr/bin/env python3
"""Audit-response-2 stage5 (P1): artificial-divergence simulation, n=100/condition.

Extends audit_response/stage5_sensitivity (n=20) with:
  - 100 replicates per condition (query x model x target identity)
  - short (272 aa, old annotation = C-terminal segment of the 408 aa extended
    sequence) vs intermediate (364 aa truncation) vs full-length (408 aa)
    OG0010211 queries, all projected onto the same E. siliculosus locus region
  - OG0012280 (463 aa) on its own locus region
  - Wilson score 95% CIs (primary) + Clopper-Pearson exact CIs (supplementary)
  - short-vs-full difference (Newcombe CI) + Fisher exact test per level/model

Mutation models identical to stage5/stage5b:
  uniform      : uniformly random positions, random substitution (pessimistic)
  conservative : uniformly random positions, substitution within physicochemical
                 groups AILMV/FYW/ST/NQ/DE/KRH/GP/C (C falls back to any other AA)
  site_weighted: positions sampled with probability weighted by site
                 conservation (weights 0.05/0.2/0.6/1.0 for conservation
                 >=0.99/>=0.8/>=0.6/else, Efraimidis-Spirakis sampling
                 without replacement) + conservative substitution (most realistic)
Number of mutated positions = round((1-target_identity)*len(query)).

Detection (same as prior): miniprot --outs=0.5 --outc=0.05 -p 0.5 --trans
against the candidate's own locus region (+/-40 kb); best hit by AS;
present = identity>=0.30 and coverage>=0.50; strict = identity>=0.35 and
coverage>=0.50; weak = coverage>=0.20 and identity>=0.25 (and not present).

Reproducibility: master seed 20261214; per-condition seed =
int(sha256(f"{master}|{query_id}|{model}|{level}")[:8],16). Seeds are recorded
in the summary CSV. miniprot 0.18-r281 (tools/env-miniprot).
"""
import collections, csv, hashlib, math, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage5_sensitivity_pocket"
MINIPROT = BASE / "tools/env-miniprot/bin/miniprot"
MASTER_SEED = 20261214
LEVELS = [0.6, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2]
REPS = 100
AA = "ACDEFGHIKLMNPQRSTVWY"
GROUPS = ["AILMV", "FYW", "ST", "NQ", "DE", "KRH", "GP", "C"]
GROUP_OF = {a: g for g in GROUPS for a in g}


def load_seqs(path):
    d, k = {}, None
    for line in open(path):
        if line.startswith(">"):
            k = line[1:].strip().split()[0]
            d[k] = ""
        else:
            d[k] += line.strip()
    return d


def site_weights(aln_rows, query):
    """Same definition as stage5b_block_model.site_weights."""
    best, bestid = None, -1
    for row in aln_rows:
        ung = row.replace("-", "")
        ident = sum(1 for a, b in zip(ung, query) if a == b) / max(len(query), 1)
        if ident > bestid:
            bestid, best = ident, row
    weights = []
    for col in range(len(best)):
        if best[col] == "-":
            continue
        residues = [r[col] for r in aln_rows if r[col] != "-"]
        cons = max(collections.Counter(residues).values()) / len(residues) if residues else 0
        weights.append(0.05 if cons >= 0.99 else 0.2 if cons >= 0.8 else 0.6 if cons >= 0.6 else 1.0)
    if len(weights) < len(query):
        weights += [1.0] * (len(query) - len(weights))
    return weights[: len(query)], round(bestid, 3)


# ---------------- queries ----------------
ext = load_seqs(BASE / "audit_response/stage1_schizocladia/seqs/brown_extended.faa")[
    "OG0010211ext|Ectocarpus_siliculosus"]  # 408 aa
recon = load_seqs(BASE / "locus_reprediction/seqs/reconstructed.faa")
short = recon["OG0010211|Ectocarpus_siliculosus__10082|recon"]  # 272 aa
assert ext[136:] == short, "short query is not the C-terminal segment of extended"
q12280 = recon["OG0012280|Ectocarpus_siliculosus__5679|recon"]  # 463 aa

aln10211 = [v for k, v in load_seqs(
    BASE / "audit_response/stage5_sensitivity/seqs/OG0010211_extended_plus_schizo_aln.faa").items()
    if k.startswith(("OG0010211ext", "CAN0418357"))]
w_full, id_full = site_weights(aln10211, ext)
aln12280 = [v for k, v in load_seqs(
    BASE / "audit_response/stage2_phylogeny/seqs/OG0012280_aln.faa").items()
    if k.startswith("CAND_OG0012280")]
w_12280, id_12280 = site_weights(aln12280, q12280)
print(f"site weights: OG0010211 aln rows={len(aln10211)} best-row id={id_full}; "
      f"OG0012280 aln rows={len(aln12280)} best-row id={id_12280}", flush=True)

LOCUS_10211 = BASE / "locus_reprediction/genome_regions/OG0010211_Ectocarpus_siliculosus__10082.fa"
LOCUS_12280 = BASE / "locus_reprediction/genome_regions/OG0012280_Ectocarpus_siliculosus__5679.fa"

# query_id -> (sequence, weights, locus, models)
QUERIES = {
    "OG0010211_full408": (ext, w_full, LOCUS_10211,
                          ["uniform", "conservative", "site_weighted"]),
    "OG0010211_short272": (short, w_full[136:], LOCUS_10211,
                           ["uniform", "conservative", "site_weighted"]),
    # length-response intermediate: C-terminal 364 aa (shortest full-length
    # brown-algal form is 364 aa, Sargassum); site-weighted only, to bound cost
    "OG0010211_mid364": (ext[44:], w_full[44:], LOCUS_10211, ["site_weighted"]),
    "OG0012280_full463": (q12280, w_12280, LOCUS_12280,
                          ["uniform", "conservative", "site_weighted"]),
}
assert len(ext[44:]) == 364


def condition_seed(query_id, model, level):
    h = hashlib.sha256(f"{MASTER_SEED}|{query_id}|{model}|{level}".encode()).hexdigest()
    return int(h[:8], 16)


def mutate(seq, weights, model, level, rng):
    nmut = round((1 - level) * len(seq))
    if model == "site_weighted":
        keys = [(rng.random() ** (1.0 / w), i) for i, w in enumerate(weights)]
        pos = [i for _, i in sorted(keys, reverse=True)[:nmut]]
    else:
        pos = rng.sample(range(len(seq)), nmut)
    s = list(seq)
    for p in pos:
        orig = s[p]
        if model == "uniform":
            choices = [a for a in AA if a != orig]
        else:
            g = GROUP_OF.get(orig, "")
            choices = [a for a in g if a != orig] or [a for a in AA if a != orig]
        s[p] = rng.choice(choices)
    return "".join(s)


# ---------------- generate mutated queries ----------------
records = []  # dict per replicate
for qid, (seq, weights, locus, models) in QUERIES.items():
    for model in models:
        for level in LEVELS:
            seed = condition_seed(qid, model, level)
            rng = random.Random(seed)
            for rep in range(REPS):
                mut = mutate(seq, weights, model, level, rng)
                actual = sum(1 for a, b in zip(mut, seq) if a == b) / len(seq)
                records.append(dict(
                    name=f"{qid}__{model}__{level}__{rep}", seq=mut, query_id=qid,
                    query_len=len(seq), model=model, target_identity=level, rep=rep,
                    seed=seed, actual_identity=round(actual, 4), locus=str(locus)))
print(f"mutated queries: {len(records)}", flush=True)
(OUT / "seqs").mkdir(parents=True, exist_ok=True)
with open(OUT / "seqs/mutated_queries_n100.faa", "w") as fh:
    for r in records:
        fh.write(f">{r['name']}\n{r['seq']}\n")
# unmutated query sequences for the record
with open(OUT / "seqs/query_sequences.faa", "w") as fh:
    for qid, (seq, *_rest) in QUERIES.items():
        fh.write(f">{qid} len={len(seq)}\n{seq}\n")

# ---------------- miniprot (parallel chunks) ----------------
chunks = collections.defaultdict(list)
for r in records:
    chunks[(r["locus"], r["query_id"], r["model"])].append(r)


def run_chunk(item):
    (locus, qid, model), recs = item
    qpath = OUT / f"results/.tmp_{qid}_{model}.faa"
    paf = OUT / f"results/miniprot_{qid}_{model}.paf"
    with open(qpath, "w") as fh:
        for r in recs:
            fh.write(f">{r['name']}\n{r['seq']}\n")
    with open(paf, "w") as out:
        subprocess.run([str(MINIPROT), "-t", "1", "--outs=0.5", "--outc=0.05",
                        "-p", "0.5", "--trans", locus, str(qpath)],
                       stdout=out, stderr=subprocess.DEVNULL, check=True)
    qpath.unlink()
    return paf


with ThreadPoolExecutor(max_workers=4) as ex:
    pafs = list(ex.map(run_chunk, sorted(chunks.items())))
print(f"miniprot chunks done: {len(pafs)}", flush=True)

best = {}
for paf in pafs:
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        qname, qlen, qstart, qend = f[0], int(f[1]), int(f[2]), int(f[3])
        matches, alnlen = int(f[9]), int(f[10])
        tags = dict(t.split(":", 2)[::2] for t in f[12:] if t.count(":") >= 2)
        AS = float(tags.get("AS", 0))
        rec = dict(coverage=(qend - qstart) / qlen,
                   identity=matches / alnlen if alnlen else 0.0, AS=AS)
        if qname not in best or AS > best[qname]["AS"]:
            best[qname] = rec

rows = []
for r in records:
    b = best.get(r["name"])
    if b is None:
        verdict, cov, ident, AS = "absent_no_hit", "", "", ""
    else:
        cov, ident, AS = round(b["coverage"], 4), round(b["identity"], 4), b["AS"]
        if ident >= 0.35 and cov >= 0.50:
            verdict = "strict_present_id35"
        elif ident >= 0.30 and cov >= 0.50:
            verdict = "present_id30"
        elif cov >= 0.20 and ident >= 0.25:
            verdict = "weak_undetectable"
        else:
            verdict = "absent_below_weak"
    rows.append(dict(query_id=r["query_id"], query_len=r["query_len"], model=r["model"],
                     target_identity=r["target_identity"], rep=r["rep"], seed=r["seed"],
                     actual_identity_to_original=r["actual_identity"],
                     best_coverage=cov, best_identity=ident, best_AS=AS, verdict=verdict))


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", path, len(rows), "rows", flush=True)


write_csv(OUT / "results/simulation_replicates_n100.csv", rows)

# ---------------- CIs + summary ----------------
from scipy import stats

Z = 1.959963984540054  # 97.5th percentile, standard normal


def wilson(k, n):
    if n == 0:
        return ("", "")
    p = k / n
    den = 1 + Z * Z / n
    cen = (p + Z * Z / (2 * n)) / den
    half = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / den
    return (round(max(0.0, cen - half), 4), round(min(1.0, cen + half), 4))


def clopper_pearson(k, n):
    lo = 0.0 if k == 0 else stats.beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(0.975, k + 1, n - k)
    return (round(float(lo), 4), round(float(hi), 4))


def median(vals):
    vals = sorted(vals)
    m = len(vals)
    return round(vals[m // 2] if m % 2 else (vals[m // 2 - 1] + vals[m // 2]) / 2, 4) if m else ""


summ = []
for qid, (seq, weights, locus, models) in QUERIES.items():
    for model in models:
        for level in LEVELS:
            sub = [r for r in rows if r["query_id"] == qid and r["model"] == model
                   and r["target_identity"] == level]
            c = collections.Counter(r["verdict"] for r in sub)
            n = len(sub)
            k_pres = c["strict_present_id35"] + c["present_id30"]
            k_strict = c["strict_present_id35"]
            wp, ws = wilson(k_pres, n), wilson(k_strict, n)
            cp = clopper_pearson(k_pres, n)
            summ.append(dict(
                query_id=qid, query_len=len(seq), model=model, target_identity=level,
                n=n, seed=condition_seed(qid, model, level),
                mean_actual_identity=round(sum(r["actual_identity_to_original"] for r in sub) / n, 4),
                n_present_id30=k_pres, rate_present=round(k_pres / n, 4),
                wilson95_lo=wp[0], wilson95_hi=wp[1],
                clopper_pearson95_lo=cp[0], clopper_pearson95_hi=cp[1],
                n_strict_id35=k_strict, rate_strict=round(k_strict / n, 4),
                wilson95_strict_lo=ws[0], wilson95_strict_hi=ws[1],
                n_weak=c["weak_undetectable"],
                n_absent=c["absent_no_hit"] + c["absent_below_weak"],
                median_best_coverage=median([r["best_coverage"] for r in sub if r["best_coverage"] != ""]),
                median_best_identity=median([r["best_identity"] for r in sub if r["best_identity"] != ""])))
write_csv(OUT / "results/simulation_summary_n100.csv", summ)
for s in summ:
    print(s["query_id"], s["model"], s["target_identity"],
          f"present {s['n_present_id30']}/{s['n']} [{s['wilson95_lo']}-{s['wilson95_hi']}]",
          f"strict {s['n_strict_id35']}/{s['n']}", flush=True)

# ---------------- short vs full comparison (Newcombe + Fisher) ----------------
def newcombe_diff(k1, n1, k2, n2):
    """95% CI for p1-p2 (Newcombe hybrid score, method 10)."""
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    p1, p2 = k1 / n1, k2 / n2
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return round(d, 4), round(lo, 4), round(hi, 4)


comp = []
lookup = {(s["query_id"], s["model"], s["target_identity"]): s for s in summ}
for model in ["uniform", "conservative", "site_weighted"]:
    for level in LEVELS:
        a = lookup[("OG0010211_full408", model, level)]
        b = lookup[("OG0010211_short272", model, level)]
        d, lo, hi = newcombe_diff(a["n_present_id30"], a["n"], b["n_present_id30"], b["n"])
        _, p_fisher = stats.fisher_exact(
            [[a["n_present_id30"], a["n"] - a["n_present_id30"]],
             [b["n_present_id30"], b["n"] - b["n_present_id30"]]])
        comp.append(dict(comparison="OG0010211_full408_minus_short272", model=model,
                         target_identity=level,
                         rate_full=a["rate_present"], rate_short=b["rate_present"],
                         diff_full_minus_short=d, newcombe95_lo=lo, newcombe95_hi=hi,
                         fisher_exact_p=round(float(p_fisher), 6)))
# length series at site_weighted: mid364 vs short272, full408 vs mid364
for hi_q, lo_q in [("OG0010211_mid364", "OG0010211_short272"),
                   ("OG0010211_full408", "OG0010211_mid364")]:
    for level in LEVELS:
        a = lookup[(hi_q, "site_weighted", level)]
        b = lookup[(lo_q, "site_weighted", level)]
        d, lo, hi = newcombe_diff(a["n_present_id30"], a["n"], b["n_present_id30"], b["n"])
        _, p_fisher = stats.fisher_exact(
            [[a["n_present_id30"], a["n"] - a["n_present_id30"]],
             [b["n_present_id30"], b["n"] - b["n_present_id30"]]])
        comp.append(dict(comparison=f"{hi_q}_minus_{lo_q}", model="site_weighted",
                         target_identity=level,
                         rate_full=a["rate_present"], rate_short=b["rate_present"],
                         diff_full_minus_short=d, newcombe95_lo=lo, newcombe95_hi=hi,
                         fisher_exact_p=round(float(p_fisher), 6)))
write_csv(OUT / "results/short_vs_full_comparison.csv", comp)
for c in comp:
    print(c, flush=True)
print("DONE master_seed", MASTER_SEED)
