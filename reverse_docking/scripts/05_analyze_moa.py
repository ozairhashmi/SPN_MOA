#!/usr/bin/env python3
"""
05_analyze_moa.py -- turn cross-docking scores into a ranked MOA hypothesis list.

Raw docking affinity cannot be compared across targets: a big greasy pocket
scores every ligand well. So each target is normalised against its own null
distribution, built from the ligands marked role=background, before targets are
ranked for each active compound.

  python 05_analyze_moa.py --outdir work
  python 05_analyze_moa.py --outdir work --zscore robust \
      --annotations target_annotations.csv --top 10

What it computes
  z            (score - centre_background) / spread_background, per target and
               per scoring function. Negative = binds better than the null set.
  consensus_z  mean z over every scoring function present.
  LE           ligand efficiency, -affinity / heavy atoms, to damp the size bias
               that favours large compounds.
  rank         targets ordered by consensus_z for each active.
  rank product geometric mean of a target's rank across the actives, so a target
               must do well for the whole series, not one compound.

Validation. Any ligand with role=control and a known_target string is used to
ask whether the pipeline recovers published mechanisms: its known target is
matched against the target name and, if given, the annotation table, and the
rank it lands at is reported. Without controls the ranking has no measured
accuracy, so this is printed first.

Outputs, under <outdir>:
  zscores.csv              every target x ligand with raw, z and LE values
  target_ranking.csv       consensus MOA ranking across the actives
  per_ligand_ranking.csv   each ligand's own top targets
  validation_controls.csv  recovered rank of each control's known target
  moa_summary.md           the same, in prose, with the caveats
"""
from __future__ import annotations

import argparse
import math
import random
import re
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import read_csv, write_csv, as_float, log, resolve_path


def parse_args():
    p = argparse.ArgumentParser(
        description="Rank candidate targets from cross-docking scores.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--outdir", default="work")
    p.add_argument("--scores", default=None, help="default <outdir>/docking_best.csv")
    p.add_argument("--ligand-table", default=None, help="default <outdir>/ligands.csv")
    p.add_argument("--sites", default=None,
                   help="default <outdir>/sites.csv; needed to collapse duplicates")
    p.add_argument("--collapse-duplicates", dest="collapse", action="store_true",
                   default=True,
                   help="treat structures of the same protein as one target. A panel "
                        "often holds several structures of one protein (three "
                        "sortases, four GAPDHs), and a compound that likes one will "
                        "like them all, which inflates the apparent consensus")
    p.add_argument("--no-collapse-duplicates", dest="collapse", action="store_false")
    p.add_argument("--identity-cut", type=float, default=0.9,
                   help="sequence identity at which two structures count as the "
                        "same protein")
    p.add_argument("--annotations", nargs="+", default=None,
                   help="CSV mapping target -> gene/uniprot/description; used for "
                        "readable labels and for matching control known_target")
    p.add_argument("--zscore", choices=["standard", "robust"], default="robust",
                   help="standard uses mean/sd, robust uses median/1.4826*MAD")
    p.add_argument("--min-background", type=int, default=8,
                   help="smallest background set a target needs to be normalised")
    p.add_argument("--primary", default=None,
                   help="scoring column to rank on (default: consensus of all)")
    p.add_argument("--top", type=int, default=10, help="rows printed and summarised")
    p.add_argument("--max-affinity", type=float, default=-2.0,
                   help="a target whose mean affinity is weaker than this is flagged: "
                        "positive or near-zero scores mean the ligand never fitted the "
                        "box, not that the target is a poor binder")
    p.add_argument("--max-failed-frac", type=float, default=0.2,
                   help="flag a target when more than this fraction of its poses "
                        "failed (scored positive)")
    p.add_argument("--keep-failed", dest="drop_failed", action="store_false",
                   default=True,
                   help="rank the QC-flagged targets anyway, marked by qc_flag; "
                        "by default they are left out, since a target whose poses "
                        "did not fit the box has no meaningful score")
    p.add_argument("--active-role", nargs="+", default=["active"],
                   help="role label(s) counted as actives; give several to declare "
                        "chemotype groups, e.g. --active-role active_pyrazolone "
                        "active_chalcone")
    p.add_argument("--background-role", default="background")
    p.add_argument("--control-role", default="control")
    p.add_argument("--group-by",
                   choices=["auto", "structure", "role", "agreement", "none"],
                   default="auto",
                   help="how to form compound groups for the group-wise ranking. "
                        "structure: cluster the actives by chemical similarity "
                        "(Morgan/Tanimoto), so one chemotype = one group. "
                        "role: the role labels you declared. agreement: cluster by "
                        "how similarly they rank the panel. auto: role when you "
                        "declared more than one, else structure, else agreement")
    p.add_argument("--tanimoto-cut", type=float, default=0.4,
                   help="Tanimoto threshold for --group-by structure")
    p.add_argument("--fp-radius", type=int, default=2, help="Morgan fingerprint radius")
    p.add_argument("--fp-bits", type=int, default=2048, help="Morgan fingerprint length")
    p.add_argument("--agreement-cut", type=float, default=0.5,
                   help="mean Spearman rho at which two clusters are merged "
                        "under --group-by agreement")
    p.add_argument("--agreement-perms", type=int, default=2000,
                   help="permutations for the agreement p-value (0 to skip)")
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def spearman_rho(a, b):
    """Rank correlation of two equal-length rank vectors (ranks already 1..n)."""
    n = len(a)
    if n < 3:
        return None
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den else None


def perm_pvalue(a, b, rho, perms, rng):
    """Two-sided permutation p-value for a rank correlation."""
    if rho is None or perms <= 0:
        return None
    bb, hits = list(b), 0
    for _ in range(perms):
        rng.shuffle(bb)
        r = spearman_rho(a, bb)
        if r is not None and abs(r) >= abs(rho) - 1e-12:
            hits += 1
    return (hits + 1) / (perms + 1)


def cluster_by_similarity(items, sim, cut):
    """Average-linkage agglomerative clustering on a similarity dict."""
    clusters = [[i] for i in items]
    while len(clusters) > 1:
        best, pair = None, None
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                vals = [sim.get((a, b), sim.get((b, a)))
                        for a in clusters[i] for b in clusters[j]]
                vals = [v for v in vals if v is not None]
                if not vals:
                    continue
                m = sum(vals) / len(vals)
                if best is None or m > best:
                    best, pair = m, (i, j)
        if best is None or best < cut:
            break
        i, j = pair
        clusters[i] = clusters[i] + clusters[j]
        clusters.pop(j)
    return sorted((sorted(c) for c in clusters), key=lambda c: (-len(c), c[0]))


AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


def receptor_sequence(pdb_path):
    """One-letter sequence of a cleaned receptor, from its CA atoms."""
    seq, seen = [], set()
    try:
        with open(pdb_path, errors="replace") as fh:
            for line in fh:
                if not line.startswith(("ATOM  ", "HETATM")):
                    continue
                if line[12:16].strip() != "CA":
                    continue
                key = (line[21], line[22:27])
                if key in seen:
                    continue
                seen.add(key)
                seq.append(AA3TO1.get(line[17:20].strip().upper(), "X"))
    except OSError:
        return ""
    return "".join(seq)


def same_protein(a, b, cut):
    """Cheap k-mer screen, then an alignment-free identity ratio."""
    if not a or not b:
        return False
    la, lb = len(a), len(b)
    if min(la, lb) / max(la, lb) < 0.8:
        return False
    ka = {a[i:i + 4] for i in range(la - 3)}
    kb = {b[i:i + 4] for i in range(lb - 3)}
    if not ka or not kb:
        return False
    jac = len(ka & kb) / len(ka | kb)
    if jac < 0.35:
        return False
    import difflib
    return difflib.SequenceMatcher(None, a, b, autojunk=False).ratio() >= cut


def collapse_duplicate_targets(targets, sites, cut, log_fn, bases=()):
    """
    Group structures of the same protein.

    Returns {target: representative} and {representative: [members]}. The
    representative is the experimental structure with the longest chain, so an
    AlphaFold model only represents a protein that has no solved structure.
    """
    seqs = {}
    for s in sites:
        tgt = s.get("target")
        if tgt in targets:
            path = resolve_path(s.get("receptor_pdb", ""), *bases)
            seqs[tgt] = receptor_sequence(path) if path else ""
    missing = [t for t in targets if not seqs.get(t)]
    if len(missing) == len(targets):
        log_fn("[warn] no receptor sequence could be read; duplicates not collapsed")
        return {}, {}
    order = sorted(targets, key=lambda x: -len(seqs.get(x, "")))
    groups, assigned = [], set()
    for a in order:
        if a in assigned or not seqs.get(a):
            continue
        members = [a]
        assigned.add(a)
        for b in order:
            if b in assigned or not seqs.get(b):
                continue
            if same_protein(seqs[a], seqs[b], cut):
                members.append(b)
                assigned.add(b)
        groups.append(sorted(members))
    for t in targets:          # anything without a sequence stands alone
        if t not in assigned:
            groups.append([t])
    rep_of, members_of = {}, {}
    for g in groups:
        exp = [x for x in g if not x.upper().startswith("AF-")]
        pool = exp or g
        rep = max(pool, key=lambda x: (len(seqs.get(x, "")), x))
        members_of[rep] = g
        for x in g:
            rep_of[x] = rep
    return rep_of, members_of


def structure_clusters(members, smiles, cut, radius, bits):
    """
    Butina-style clustering of the actives on Morgan/Tanimoto similarity.

    One chemotype becomes one group; a compound with no close neighbour forms a
    group of its own and so is reported on its own terms. Returns
    (clusters, similarity dict) or (None, None) when RDKit is unavailable.
    """
    try:
        from rdkit import Chem, RDLogger, DataStructs
        from rdkit.Chem import rdFingerprintGenerator
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        return None, None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits)
    fps = {}
    for m in members:
        smi = smiles.get(m)
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            continue
        fps[m] = gen.GetFingerprint(mol)
    if len(fps) < 2:
        return None, None
    ids = [m for m in members if m in fps]
    sim = {}
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            sim[(a, b)] = DataStructs.TanimotoSimilarity(fps[a], fps[b])

    def s(a, b):
        return 1.0 if a == b else sim.get((a, b), sim.get((b, a), 0.0))

    left, clusters = set(ids), []
    while left:
        seed = max(left, key=lambda x: (sum(1 for y in left if s(x, y) >= cut), x))
        cl = sorted(y for y in left if s(seed, y) >= cut)
        clusters.append(cl)
        left -= set(cl)
    # compounds RDKit could not read keep their own group
    for m in members:
        if m not in fps:
            clusters.append([m])
    return sorted(clusters, key=lambda c: (-len(c), c[0])), sim


def centre_spread(vals, how):
    vals = [v for v in vals if v is not None]
    if len(vals) < 2:
        return None, None
    if how == "standard":
        return st.mean(vals), st.pstdev(vals)
    med = st.median(vals)
    mad = st.median([abs(v - med) for v in vals])
    return med, 1.4826 * mad


def main():
    args = parse_args()
    out = Path(args.outdir)
    rows = read_csv(args.scores or out / "docking_best.csv")
    if not rows:
        sys.exit("[fatal] no docking_best.csv -- run 04_run_docking.py first")
    ligs = {l["lig_id"]: l for l in read_csv(args.ligand_table or out / "ligands.csv")}

    # Several files may be given: the PDB panel's annotations and the AlphaFold
    # panel's, for instance. Later files win on a clash. A panel CSV written by
    # 00_build_target_panel.py can be passed straight in.
    ann = {}
    for path in (args.annotations or []):
        if not Path(path).exists():
            log(f"[warn] annotations file not found: {path}"); continue
        for a in read_csv(path):
            key = (a.get("target") or a.get("pdb_id") or "").upper()
            if key:
                ann.setdefault(key, {}).update({k: v for k, v in a.items() if v})
    if args.annotations:
        log(f"annotations loaded for {len(ann)} target(s)")

    def label(t):
        a = ann.get(t.upper(), {})
        bits = [a.get("gene"), a.get("description") or a.get("protein")]
        bits = [b for b in bits if b]
        return f"{t} ({'; '.join(bits)})" if bits else t

    # which score columns exist
    score_cols = ["affinity_kcal_mol"] + sorted(
        c for c in rows[0] if c.startswith("score_") and any(
            as_float(r.get(c)) is not None for r in rows))
    log(f"scoring columns: {score_cols}")

    for r in rows:
        lig = ligs.get(r["lig_id"], {})
        r["role"] = (r.get("role") or lig.get("role") or "").strip().lower()
        r["mic_uM"] = r.get("mic_uM") or lig.get("mic_uM") or ""
        r["known_target"] = (r.get("known_target") or lig.get("known_target") or "").strip()
        r["heavy_atoms"] = as_float(r.get("heavy_atoms") or lig.get("heavy_atoms"))
        for c in score_cols:
            r[c] = as_float(r.get(c))

    targets = sorted({r["target"] for r in rows})
    by_target = {t: [r for r in rows if r["target"] == t] for t in targets}

    # ---- QC: failed poses, then failed targets ------------------------------ #
    # A positive affinity means the ligand never fitted the box: the pose is an
    # artifact, not a weak binder. Such pairs are excluded from the target's null
    # distribution and from its ranking, rather than condemning the whole target
    # for one bad pose.
    n_bad_pairs = 0
    for r in rows:
        a = r["affinity_kcal_mol"]
        if a is None or a > 0:
            r["qc_pair"] = "no pose" if a is None else f"positive affinity {a:.2f}"
            n_bad_pairs += 1
        else:
            r["qc_pair"] = ""

    failed = {}
    for tt in targets:
        grp = by_target[tt]
        ok = [r["affinity_kcal_mol"] for r in grp if not r["qc_pair"]]
        frac = 1 - len(ok) / len(grp) if grp else 1.0
        if not ok:
            failed[tt] = "no pose scored"
        elif st.mean(ok) > args.max_affinity:
            failed[tt] = (f"mean affinity {st.mean(ok):.2f} kcal/mol is weaker "
                          f"than {args.max_affinity}")
        elif frac > args.max_failed_frac:
            failed[tt] = f"{frac:.0%} of poses failed"
    for tt in targets:
        for r in by_target[tt]:
            r["qc_flag"] = failed.get(tt, "")
    if n_bad_pairs:
        log(f"[warn] {n_bad_pairs} pose(s) scored positive and were excluded "
            f"from the normalisation and the rankings")
    if failed:
        log(f"[warn] {len(failed)} target(s) look like failed dockings "
            f"(box too small, bad receptor, or clashing pose): "
            f"{', '.join(sorted(failed))}")
        if args.drop_failed:
            targets = [tt for tt in targets if tt not in failed]
            rows = [r for r in rows if r["target"] not in failed]
            by_target = {tt: by_target[tt] for tt in targets}
            log(f"       left out of the rankings; "
                f"{len(targets)} target(s) remain")

    # ---- per-target normalisation ------------------------------------------ #
    skipped = []
    for t in targets:
        grp = by_target[t]
        bg = [r for r in grp if r["role"] == args.background_role
              and not r.get("qc_pair")]
        if len(bg) < args.min_background:
            skipped.append((t, len(bg)))
        for c in score_cols:
            mu, sd = centre_spread([r[c] for r in bg], args.zscore)
            for r in grp:
                r[f"z_{c}"] = (round((r[c] - mu) / sd, 4)
                               if (r[c] is not None and mu is not None and sd) else None)
        # ligand efficiency, normalised the same way
        for r in grp:
            a, h = r["affinity_kcal_mol"], r["heavy_atoms"]
            r["LE"] = round(-a / h, 4) if (a is not None and h) else None
        mu, sd = centre_spread([r["LE"] for r in bg], args.zscore)
        for r in grp:
            r["z_LE"] = (round((r["LE"] - mu) / sd, 4)
                         if (r["LE"] is not None and mu is not None and sd) else None)
        n_bg = len(bg)
        for r in grp:
            r["n_background"] = n_bg

    if skipped:
        log(f"[warn] {len(skipped)} target(s) had fewer than --min-background "
            f"background ligands; their z values are reported but are unstable: "
            f"{skipped[:6]}{' ...' if len(skipped) > 6 else ''}")

    zcols = [f"z_{c}" for c in score_cols]
    for r in rows:
        if r.get("qc_pair"):
            r["consensus_z"] = None       # an artifact pose is not a result
            continue
        zs = [r[c] for c in zcols if r.get(c) is not None]
        r["consensus_z"] = round(sum(zs) / len(zs), 4) if zs else None
    rank_on = args.primary if args.primary else "consensus_z"
    if rank_on not in rows[0]:
        sys.exit(f"[fatal] --primary {rank_on} is not a column")

    # ---- collapse structures of the same protein ---------------------------- #
    # Each structure keeps its own null distribution (normalisation above), then
    # a protein is represented by its best-scoring structure for each ligand --
    # ensemble-docking semantics -- so the protein is ranked once, not N times.
    dup_note = ""
    if args.collapse:
        sites_path = Path(args.sites or out / "sites.csv")
        sites_rows = read_csv(sites_path) if sites_path.exists() else []
        if not sites_rows:
            log(f"[warn] {sites_path} not found; duplicate structures not collapsed")
        else:
            rep_of, members_of = collapse_duplicate_targets(
                targets, sites_rows, args.identity_cut, log,
                bases=(sites_path.parent, out, Path.cwd()))
            merged = {k: v for k, v in members_of.items() if len(v) > 1}
            if merged:
                write_csv([dict(protein=rep, representative=rep, structure=m,
                                n_structures=len(ms))
                           for rep, ms in sorted(members_of.items()) for m in ms],
                          out / "target_duplicates.csv")
                best = {}
                for r in rows:
                    rep = rep_of.get(r["target"], r["target"])
                    k = (rep, r["lig_id"])
                    cz = r.get("consensus_z")
                    cur = best.get(k)
                    if cur is None or (cz is not None and
                                       (cur.get("consensus_z") is None
                                        or cz < cur["consensus_z"])):
                        row = dict(r)
                        row["structure_used"] = r["target"]
                        row["n_structures"] = len(members_of.get(rep, [rep]))
                        row["target"] = rep
                        best[k] = row
                rows = list(best.values())
                targets = sorted({r["target"] for r in rows})
                by_target = {tt: [r for r in rows if r["target"] == tt]
                             for tt in targets}
                n_col = sum(len(v) - 1 for v in merged.values())
                dup_note = (f"{n_col} redundant structure(s) merged into "
                            f"{len(merged)} protein(s)")
                log(f"collapsed duplicates: {dup_note}; "
                    f"{len(targets)} distinct protein(s) remain")
                for rep, ms in sorted(merged.items(), key=lambda kv: -len(kv[1])):
                    log(f"    {rep} <- {', '.join(x for x in ms if x != rep)}")

    write_csv(sorted(rows, key=lambda r: (r["lig_id"], r.get(rank_on) is None,
                                          r.get(rank_on) or 0)),
              out / "zscores.csv")

    # ---- per-ligand target ranking ----------------------------------------- #
    per_lig = []
    ranks = {}   # lig_id -> {target: rank}
    for lid in sorted({r["lig_id"] for r in rows}):
        grp = [r for r in rows if r["lig_id"] == lid and r.get(rank_on) is not None]
        grp.sort(key=lambda r: r[rank_on])
        ranks[lid] = {r["target"]: i + 1 for i, r in enumerate(grp)}
        for i, r in enumerate(grp):
            per_lig.append(dict(lig_id=lid, role=r["role"], rank=i + 1,
                                target=r["target"], target_label=label(r["target"]),
                                affinity_kcal_mol=r["affinity_kcal_mol"],
                                consensus_z=r["consensus_z"], LE=r["LE"],
                                z_LE=r["z_LE"], n_background=r["n_background"],
                                n_targets=len(grp)))
    write_csv(per_lig, out / "per_ligand_ranking.csv")

    # ---- consensus: overall and per group ---------------------------------- #
    ACTIVE = {r.strip().lower() for r in args.active_role}
    role_of = {r["lig_id"]: r["role"] for r in rows}
    actives = sorted({r["lig_id"] for r in rows if r["role"] in ACTIVE})

    def consensus_for(members):
        """Rank every target for one set of compounds, by rank product."""
        out_rows = []
        for t in targets:
            rr = [ranks[a][t] for a in members if t in ranks.get(a, {})]
            zz = [r["consensus_z"] for r in by_target[t]
                  if r["lig_id"] in members and r["consensus_z"] is not None]
            if not rr or not zz:
                continue
            n_t = max(len(ranks[a]) for a in members)
            aff = [r["affinity_kcal_mol"] for r in by_target[t]
                   if r["lig_id"] in members and r["affinity_kcal_mol"] is not None
                   and not r.get("qc_pair")]
            out_rows.append(dict(
                target=t, target_label=label(t), n_actives=len(rr),
                rank_product=round(math.exp(sum(math.log(x) for x in rr) / len(rr)), 3),
                mean_rank=round(sum(rr) / len(rr), 2),
                best_rank=min(rr), worst_rank=max(rr),
                mean_consensus_z=round(sum(zz) / len(zz), 4),
                best_consensus_z=round(min(zz), 4),
                borda=round(sum(n_t - x + 1 for x in rr), 1),
                mean_affinity=round(st.mean(aff), 3) if aff else None,
                qc_flag=by_target[t][0].get("qc_flag", ""),
                n_background=by_target[t][0]["n_background"]))
        out_rows.sort(key=lambda d: (d["rank_product"], d["mean_consensus_z"]))
        for i, d in enumerate(out_rows):
            d["consensus_rank"] = i + 1
        return out_rows

    CONS_FIELDS = ["consensus_rank", "target", "target_label", "rank_product",
                   "mean_rank", "best_rank", "worst_rank", "mean_consensus_z",
                   "best_consensus_z", "borda", "mean_affinity", "qc_flag",
                   "n_actives", "n_background"]

    # --- how similarly do the actives rank the panel? ---
    agree_rows, groups, mean_rho = [], [], None
    sim = {}
    if len(actives) >= 2:
        shared = sorted(set.intersection(*[set(ranks[a]) for a in actives]))
        if len(shared) >= 3:
            rng = random.Random(args.seed)
            for i in range(len(actives)):
                for j in range(i + 1, len(actives)):
                    a, b = actives[i], actives[j]
                    va = [ranks[a][t] for t in shared]
                    vb = [ranks[b][t] for t in shared]
                    rho = spearman_rho(va, vb)
                    sim[(a, b)] = rho
                    agree_rows.append(dict(
                        lig_a=a, role_a=role_of.get(a, ""), lig_b=b,
                        role_b=role_of.get(b, ""), n_targets=len(shared),
                        spearman_rho=round(rho, 4) if rho is not None else None,
                        p_permutation=perm_pvalue(va, vb, rho, args.agreement_perms, rng)))
            vals = [v for v in sim.values() if v is not None]
            mean_rho = round(sum(vals) / len(vals), 4) if vals else None
            write_csv(agree_rows, out / "mechanism_agreement.csv")
            if len(shared) < 10:
                log(f"[warn] only {len(shared)} shared targets: the agreement "
                    f"correlations are unstable at this panel size")
        else:
            log("[warn] fewer than 3 shared targets: skipping the agreement test")

    # --- form the groups ---
    declared = sorted({role_of[a] for a in actives})
    smiles_of = {r["lig_id"]: r.get("smiles", "") for r in rows}
    for lid, l in ligs.items():
        if l.get("smiles"):
            smiles_of[lid] = l["smiles"]
    struct_cl, tanimoto = (None, None)
    if len(actives) >= 2 and args.group_by in ("auto", "structure"):
        struct_cl, tanimoto = structure_clusters(
            actives, smiles_of, args.tanimoto_cut, args.fp_radius, args.fp_bits)
        if struct_cl:
            write_csv([dict(lig_a=a, lig_b=b, tanimoto=round(v, 4))
                       for (a, b), v in sorted(tanimoto.items())],
                      out / "structure_similarity.csv")

    mode = args.group_by
    if mode == "auto":
        mode = ("role" if len(declared) > 1
                else "structure" if struct_cl
                else "agreement")
    if mode == "role" and declared:
        groups = [(r, sorted(a for a in actives if role_of[a] == r)) for r in declared]
    elif mode == "structure":
        if not struct_cl:
            struct_cl, tanimoto = structure_clusters(
                actives, smiles_of, args.tanimoto_cut, args.fp_radius, args.fp_bits)
        if not struct_cl:
            log("[warn] --group-by structure needs RDKit and a smiles column in "
                "ligands.csv; falling back to rank agreement")
            mode = "agreement"
            cl = (cluster_by_similarity(actives, sim, args.agreement_cut)
                  if any(v is not None for v in sim.values()) else [])
            groups = [(f"group{i+1}", m) for i, m in enumerate(cl)]
        else:
            groups = [(f"chemotype{i+1}", m) for i, m in enumerate(struct_cl)]
    elif mode == "agreement" and any(v is not None for v in sim.values()):
        cl = cluster_by_similarity(actives, sim, args.agreement_cut)
        groups = [(f"group{i+1}", m) for i, m in enumerate(cl)]
    else:
        groups = []
    if len(groups) == 1:
        groups = []          # one group is just the overall ranking

    if groups:
        write_csv([dict(lig_id=l, group=g, role=role_of.get(l, ""),
                        n_in_group=len(m))
                   for g, m in groups for l in m],
                  out / "mechanism_groups.csv")

    # --- write them ---
    consensus = consensus_for(actives) if actives else []
    if not actives:
        log(f"[warn] no ligand has a role in {sorted(ACTIVE)}; "
            f"skipping the consensus ranking")
    else:
        write_csv(consensus, out / "target_ranking.csv", fields=CONS_FIELDS)
    group_cons = {}
    for g, members in groups:
        gc = consensus_for(members)
        group_cons[g] = (members, gc)
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", g)
        write_csv(gc, out / f"target_ranking_{safe}.csv", fields=CONS_FIELDS)

    # ---- control validation ------------------------------------------------- #
    def matches(target, pattern):
        """Does this target answer to the control's known_target description?"""
        a = ann.get(target.upper(), {})
        hay = " | ".join([target] + [str(v) for v in a.values() if v]).lower()
        # whole phrases first, separated by , / ; or the word "or"
        toks = [x.strip() for x in re.split(r"[,/;]| or ", pattern.lower()) if x.strip()]
        if any(re.search(re.escape(x), hay) for x in toks):
            return True
        # then the annotation's gene symbol against any word of the pattern, which
        # catches "enoyl-ACP reductase FabK" vs a description that only says fabK
        gene = str(a.get("gene", "")).strip().lower()
        if len(gene) >= 3:
            words = set(re.findall(r"[a-z0-9]{3,}", pattern.lower()))
            if gene in words:
                return True
        return False

    val = []
    for lid in sorted({r["lig_id"] for r in rows
                       if r["role"] == args.control_role and r["known_target"]}):
        kt = next(r["known_target"] for r in rows if r["lig_id"] == lid)
        rk = ranks.get(lid, {})
        hits = sorted(((rank, t) for t, rank in rk.items() if matches(t, kt)))
        n = len(rk)
        val.append(dict(lig_id=lid, known_target=kt, n_targets=n,
                        n_matching_targets=len(hits),
                        best_rank=hits[0][0] if hits else None,
                        best_match=hits[0][1] if hits else None,
                        percentile=(round(100.0 * hits[0][0] / n, 1)
                                    if hits and n else None),
                        in_top1=int(bool(hits and hits[0][0] <= 1)),
                        in_top3=int(bool(hits and hits[0][0] <= 3)),
                        in_top10pct=int(bool(hits and n and hits[0][0] <= max(1, n // 10)))))
    if val:
        write_csv(val, out / "validation_controls.csv")

    # ---- summary ------------------------------------------------------------ #
    lines = ["# Reverse-docking MOA prediction", ""]
    lines.append(f"- targets screened: **{len(targets)}** distinct protein(s)"
                 + (f", after merging {dup_note}" if dup_note else ""))
    lines.append(f"- actives: **{len(actives)}** ({', '.join(actives) or 'none'})")
    nbg = len({r['lig_id'] for r in rows if r['role'] == args.background_role})
    lines.append(f"- background ligands for normalisation: **{nbg}**")
    lines.append(f"- z-score: **{args.zscore}**, ranked on **{rank_on}**")
    if failed:
        lines.append(f"- **{len(failed)} target(s) flagged as failed dockings** "
                     f"({', '.join(sorted(failed))}); their rows carry `qc_flag`. "
                     + ("They are left out of the rankings; `--keep-failed` ranks "
                        "them anyway. Re-run those targets with a larger "
                        "`--box-size` in 01." if args.drop_failed else
                        "They are still ranked; treat their positions as "
                        "meaningless."))
    lines.append("")

    scored = [v for v in val if v["best_rank"]]
    lines.append("## Does the ranking work? (control recovery)")
    lines.append("")
    if not val:
        lines.append("No control compounds with a `known_target` were supplied, so the "
                     "ranking below has **no measured accuracy**. Add approved drugs "
                     "with known targets as `role=control` to calibrate it.")
    else:
        t1 = sum(v["in_top1"] for v in val); t3 = sum(v["in_top3"] for v in val)
        lines.append(f"{len(val)} control(s); known target recovered at rank 1 for "
                     f"**{t1}**, within the top 3 for **{t3}**.")
        lines.append("")
        lines.append("| control | known target | best rank | of | percentile |")
        lines.append("|---|---|---|---|---|")
        for v in val:
            lines.append(f"| {v['lig_id']} | {v['known_target']} | "
                         f"{v['best_rank'] or 'not in panel'} | {v['n_targets']} | "
                         f"{v['percentile'] if v['percentile'] is not None else '-'} |")
        if scored:
            lines.append("")
            lines.append(f"Median recovered percentile: "
                         f"**{st.median([v['percentile'] for v in scored]):.1f}%** "
                         f"(50% would be chance).")
    lines.append("")

    # --- do the actives share a mechanism at all? ---
    lines.append("## Do the actives share a mechanism?")
    lines.append("")
    if not agree_rows:
        lines.append("Not testable: fewer than two actives, or fewer than three "
                     "targets shared between them.")
    else:
        strong = [a for a in agree_rows if (a["spearman_rho"] or 0) >= 0.5]
        lines.append(f"Pairwise Spearman correlation between the actives' target "
                     f"rankings over {agree_rows[0]['n_targets']} shared targets; "
                     f"mean rho = **{mean_rho}**, "
                     f"{len(strong)}/{len(agree_rows)} pair(s) at rho >= 0.5.")
        lines.append("")
        lines.append("| compound A | compound B | rho | p (perm) |")
        lines.append("|---|---|---|---|")
        for a in sorted(agree_rows, key=lambda d: -(d["spearman_rho"] or -9)):
            pv = a["p_permutation"]
            lines.append(f"| {a['lig_a']} | {a['lig_b']} | {a['spearman_rho']} | "
                         f"{'%.3f' % pv if pv is not None else '-'} |")
        lines.append("")
        if mean_rho is not None and mean_rho < 0.3:
            lines.append("**The actives do not rank the panel alike.** Treat them as "
                         "separate mechanisms: use the per-compound rankings, and do "
                         "not report the pooled rank product as a single mechanism "
                         "for the series.")
        elif mean_rho is not None and mean_rho < 0.6:
            lines.append("**Mixed.** Some pairs agree and others do not, so a single "
                         "pooled mechanism is not supported for the whole series. "
                         "Use the group-wise rankings below.")
        else:
            lines.append("The actives rank the panel consistently, so a shared "
                         "mechanism is a reasonable reading and the pooled ranking "
                         "below is interpretable.")
        lines.append("")
        lines.append("Correlated rankings are consistent with a shared mechanism; they "
                     "do not establish one, since compounds of similar size and "
                     "polarity can rank a panel alike for purely physicochemical "
                     "reasons.")
    lines.append("")

    if groups:
        lines.append(f"## Group-wise ranking ({mode})")
        lines.append("")
        for g, (members, gc) in group_cons.items():
            top1 = gc[0] if gc else None
            lines.append(f"**{g}** ({', '.join(members)}) -> top target: "
                         + (f"{top1['target_label']} "
                            f"(rank product {top1['rank_product']}, "
                            f"mean z {top1['mean_consensus_z']})" if top1 else "none")
                         + f"  [`target_ranking_{re.sub(r'[^A-Za-z0-9._-]+', '_', g)}.csv`]")
        lines.append("")

    if consensus:
        lines.append(f"## Pooled ranking across all {len(actives)} actives "
                     f"(top {min(args.top, len(consensus))})")
        lines.append("")
        if mean_rho is not None and mean_rho < 0.6:
            lines.append("_Read this with the agreement result above: pooling assumes "
                         "one mechanism for the whole series._")
            lines.append("")
        lines.append("| # | target | rank product | mean z | best z | mean affinity |")
        lines.append("|---|---|---|---|---|---|")
        for d in consensus[:args.top]:
            lines.append(f"| {d['consensus_rank']} | {d['target_label']} | "
                         f"{d['rank_product']} | {d['mean_consensus_z']} | "
                         f"{d['best_consensus_z']} | {d['mean_affinity']} |")
        lines.append("")
        lines.append("Per-compound rankings, which assume nothing about a shared "
                     "mechanism, are in `per_ligand_ranking.csv`.")
        lines.append("")
    lines += [
        "## Caveats",
        "",
        "- Docking ranks hypotheses; it does not establish a mechanism. A top-ranked",
        "  target is a candidate for biochemical testing, not a result.",
        "- Only proteins in the panel can be found. A target absent from the panel",
        "  cannot be ranked, so the list is a statement about the panel, not the proteome.",
        "- Scores are normalised per target against the background set, which removes",
        "  most of the pocket-size bias but not all of it; ligand efficiency (`z_LE`)",
        "  is reported alongside so size effects stay visible.",
        "- Rigid receptors: no induced fit, and no explicit water or membrane.",
    ]
    (out / "moa_summary.md").write_text("\n".join(lines) + "\n")

    log("")
    for ln in lines:
        log(ln)
    made = ["zscores.csv", "per_ligand_ranking.csv", "target_ranking.csv",
            "moa_summary.md"]
    if agree_rows:
        made.append("mechanism_agreement.csv")
    if groups:
        made += ["mechanism_groups.csv"] + [
            f"target_ranking_{re.sub(r'[^A-Za-z0-9._-]+', '_', g)}.csv"
            for g, _ in groups]
    log(f"\nwrote {', '.join(made)} -> {out}")


if __name__ == "__main__":
    main()
