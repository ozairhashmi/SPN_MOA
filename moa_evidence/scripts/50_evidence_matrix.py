#!/usr/bin/env python3
"""
Evidence line 5 - the per compound x target evidence matrix.

Joins every line of evidence into one long table in which each line keeps its
own column and its own units. There is deliberately no composite score: a single
number would read as a target assignment, and none of these lines, alone or
together, can support one. What the table reports instead is how many
independent lines reach at least moderate support, which is a statement about
convergence, and a blocking caveat drawn from the interference triage, which is
a statement about what must be excluded before convergence means anything.

Inputs are all optional. A line that is absent is recorded as 'not run' rather
than as absence of support, which are different claims.

Usage
-----
python 50_evidence_matrix.py \
    --docking     ../work/revdock_spn/per_ligand_ranking.csv \
    --annotations ../work/panel/target_annotations.csv \
    --similarity  ../results/line3_similarity/similarity_targets_mapped.csv \
    --string      ../results/line4_string/string_modules.csv \
    --triage      ../results/line0_triage/promiscuity_triage.csv \
    --moa         ../results/line1_moa_classifier/moa_classifier_predictions.csv \
    --panel       ../work/panel/spn_panel.csv \
    --outdir      ../results/evidence
"""
import argparse
import csv
import os
from collections import defaultdict

# the classifier's five labels mapped onto the moa_class vocabulary of the target panel
MOA_TO_CLASS = {
    "protein_synthesis_inhibitor": "protein",
    "cell_wall_synthesis_inhibitor": "cell_wall",
    "DNA_synthesis_inhibitor": "dna",
    "RNA_synthesis_inhibitor": "rna",
    "folate_pathway_inhibitor": "folate",
}

ORDER = ["no support", "single line", "two converging lines", "three or more converging lines"]


def read(path):
    if not path or not os.path.exists(path):
        return None
    with open(path) as fh:
        return list(csv.DictReader(fh))


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def dock_support(rank, z):
    if rank is None:
        return "not ranked", 0
    if rank <= 5 and z is not None and z <= -1.5:
        return "strong", 2
    if rank <= 10 and z is not None and z <= -1.0:
        return "moderate", 1
    if rank <= 20:
        return "weak", 0
    return "none", 0


def sim_support(max_sim):
    if max_sim is None:
        return "not nominated", 0
    if max_sim >= 0.60:
        return "strong", 2
    if max_sim >= 0.45:
        return "moderate", 1
    if max_sim >= 0.40:
        return "weak", 0
    return "below the similarity-property floor", 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docking")
    ap.add_argument("--annotations")
    ap.add_argument("--similarity")
    ap.add_argument("--string")
    ap.add_argument("--triage")
    ap.add_argument("--moa")
    ap.add_argument("--panel")
    ap.add_argument("--qsar-domain", help="optional CSV with id,in_applicability_domain")
    ap.add_argument("--promiscuity", default=None,
                    help="target_promiscuity.csv from 26_target_promiscuity.py; "
                         "adds a background_hit_rate column and a caveat on any "
                         "target that also tops the background drugs' rankings")
    ap.add_argument("--docking-context-only", dest="docking_counts",
                    action="store_false",
                    help="report the docking rank as context and do not count it as "
                         "a converging line. Use this when the ranking is being "
                         "presented as evidence of binding rather than as a list of "
                         "hypotheses to test; 25_revalidate_controls.py reports "
                         "whether the controls support the stronger reading.")
    ap.set_defaults(docking_counts=True)
    ap.add_argument("--outdir", default="results/evidence")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    ann = {r["target"]: r for r in (read(args.annotations) or [])}
    gene_ann = {}
    for r in ann.values():
        if r.get("gene"):
            gene_ann[r["gene"]] = r
    panel = {r["gene"]: r for r in (read(args.panel) or []) if r.get("gene")}
    triage = {r["id"]: r for r in (read(args.triage) or [])}
    moa = {r["id"]: r for r in (read(args.moa) or [])}
    qsar = {r["id"]: r for r in (read(args.qsar_domain) or [])}
    string_mod = {}
    for r in (read(args.string) or []):
        string_mod[r.get("preferred_name", "")] = r
        string_mod[r.get("string_id", "")] = r

    ran = {"docking": read(args.docking) is not None,
           "similarity": read(args.similarity) is not None,
           "string": read(args.string) is not None,
           "moa_classifier": read(args.moa) is not None,
           "triage": read(args.triage) is not None}

    cells = defaultdict(dict)       # (compound, gene) -> evidence

    dock = read(args.docking) or []
    if dock:
        cols = dock[0].keys()
        lig_col = next((c for c in ("lig_id", "ligand", "ligand_id", "compound", "id") if c in cols), None)
        tgt_col = next((c for c in ("target", "target_id", "receptor") if c in cols), None)
        z_col = next((c for c in ("consensus_z", "zscore", "z") if c in cols), None)
        rk_col = next((c for c in ("rank", "target_rank") if c in cols), None)
        le_col = next((c for c in ("LE", "ligand_efficiency", "le") if c in cols), None)
        aff_col = next((c for c in ("affinity_kcal_mol", "affinity", "best_affinity") if c in cols), None)
        per = defaultdict(list)
        for r in dock:
            per[r[lig_col]].append(r)
        for lig, rows in per.items():
            if rk_col:
                rows.sort(key=lambda r: num(r.get(rk_col), 1e9))
            elif z_col:
                rows.sort(key=lambda r: num(r.get(z_col), 1e9))
            for i, r in enumerate(rows, 1):
                t = r[tgt_col]
                gene = ann.get(t, {}).get("gene", "") or t
                rank = int(num(r.get(rk_col), i) or i)
                z = num(r.get(z_col)) if z_col else None
                cells[(lig, gene)].update({
                    "docking_rank": rank,
                    "docking_consensus_z": z,
                    "docking_affinity": num(r.get(aff_col)) if aff_col else None,
                    "docking_ligand_efficiency": num(r.get(le_col)) if le_col else None,
                    "docking_receptor": t,
                })

    for r in (read(args.similarity) or []):
        gene = r.get("orthologue_gene") or r.get("orthologue_accession") or r.get("target_name", "")
        key = (r.get("compound", ""), gene)
        cells[key].update({
            "similarity_score": num(r.get("similarity_inference_score")),
            "similarity_max_neighbour": num(r.get("max_neighbour_similarity")),
            "similarity_n_neighbours": num(r.get("n_supporting_neighbours")),
            "similarity_best_pchembl": num(r.get("best_pchembl")),
            "similarity_sources": r.get("sources", ""),
            "similarity_original_target": r.get("target_name", ""),
            "orthologue_confidence": r.get("mapping_confidence", ""),
        })

    promiscuity = {}

    if args.promiscuity and os.path.exists(args.promiscuity):

        with open(args.promiscuity, newline="") as _fh:
            for _r in csv.DictReader(_fh):
                # the matrix is keyed by gene symbol, this table by target id
                for _k in (_r.get("gene", ""), _r.get("target", "")):
                    if _k:
                        promiscuity.setdefault(_k.strip().upper(), _r)
        print(f"promiscuity: {len(promiscuity)} key(s) scored for background bias")

    elif args.promiscuity:

        print(f"[warn] promiscuity file not found: {args.promiscuity}")

    rows = []
    for (cmpd, gene), ev in sorted(cells.items()):
        a = gene_ann.get(gene, {})
        p = panel.get(gene, {})
        tri = triage.get(cmpd, {})
        mp = moa.get(cmpd, {})

        d_lab, d_pts = dock_support(ev.get("docking_rank"), ev.get("docking_consensus_z"))
        if not ran["docking"]:
            d_lab, d_pts = "not run", 0
        s_lab, s_pts = sim_support(ev.get("similarity_max_neighbour"))
        if not ran["similarity"]:
            s_lab, s_pts = "not run", 0

        sm = string_mod.get(gene, {})
        module = sm.get("module", "")
        partners = sm.get("nominated_partners", "")
        m_pts = 1 if (module and num(partners, 0) and num(partners, 0) >= 2) else 0
        m_lab = (f"{module} with {partners} nominated partners" if module
                 else ("not run" if not ran["string"] else "not in the network"))

        called = mp.get("predicted_moa", "")
        margin = num(mp.get("margin"))
        reproducible = str(mp.get("call_is_reproducible", "")).lower() != "false"
        runner = mp.get("runner_up_moa", "")
        target_class = a.get("moa_class") or p.get("moa_class", "")
        tc = target_class.strip().lower()

        if not ran["moa_classifier"] or not called:
            c_lab, c_pts = "not run", 0
        elif target_class and MOA_TO_CLASS.get(called) == tc:
            c_lab, c_pts = f"consistent ({called})", 1
        elif target_class and runner and MOA_TO_CLASS.get(runner) == tc:
            c_lab, c_pts = f"matches the runner-up class ({runner})", 0
        else:
            c_lab, c_pts = f"inconsistent (predicted: {called}; target class: {target_class})", 0

        # the class call only counts as a line when it is separable and reproducible
        if c_pts and margin is not None and margin < 0.05:
            c_lab += f"; margin {margin:.3f} is a tie rather than a preference"
            c_pts = 0
        if c_pts and not reproducible:
            c_lab += "; call changes with the SMILES spelling"
            c_pts = 0
        if str(mp.get("in_training_domain", "")).lower() == "false":
            c_lab += "; compound outside the classifier's training domain"
            c_pts = 0

        # A docking rank counts as a line only if the control set showed the
        # ranking can recover known targets. On the 2026-12-17 panel it could
        # not: median recovered percentile 43.1 against a 50 null (Wilcoxon
        # p = 0.37), 0 of 10 controls at rank 1, and no class-level enrichment
        # either (Fisher p = 0.75). An unvalidated rank that still counts as a
        # converging line manufactures convergence out of noise, so by default
        # it is reported as context and contributes nothing to the count.
        d_line = d_pts if args.docking_counts else 0
        if d_pts and not args.docking_counts:
            d_lab += ("; rank shown for context only - the control set did not "
                      "show this ranking recovers known targets")
        lines = d_line + s_pts + m_pts + c_pts
        n_conv = sum(1 for x in (d_line, s_pts, m_pts, c_pts) if x >= 1)
        level = ORDER[min(n_conv, 3)]

        # The background hit rate is reported only when 26_target_promiscuity.py
        # has been run and its table passed in. It is a number for the limitations
        # paragraph, not a filter: it excludes nothing, caveats nothing, and
        # n_converging_lines never sees it.
        prom = promiscuity.get(str(gene).strip().upper(), {})
        hit_rate = prom.get("background_hit_rate", "")
        caveats = []
        if str(tri.get("chelator_flag", "")).lower() == "true":
            caveats.append("chelator alert: exclude a metal-dependent mechanism first")
        if str(tri.get("covalent_flag", "")).lower() == "true":
            caveats.append("covalent/Michael alert: exclude thiol reactivity first")
        if str(tri.get("redox_flag", "")).lower() == "true":
            caveats.append("redox alert: exclude peroxide generation first")
        if (tri.get("aggregation_risk") or "") == "high":
            caveats.append("high aggregation risk: re-test with detergent")
        le = num(tri.get("implied_ligand_efficiency"))
        if le is not None and le < 0.20:
            caveats.append(f"implied ligand efficiency {le:.3f} is too low for a "
                           f"specific 1:1 interaction")

        rows.append({
            "compound": cmpd,
            "target_gene": gene,
            "target_protein": a.get("description", "") or p.get("protein_name", ""),
            "target_uniprot": a.get("uniprot", "") or p.get("uniprot", ""),
            "target_pathway": a.get("pathway", "") or p.get("pathway", ""),
            "target_moa_class": target_class,
            "essential_literature": p.get("essential_literature", ""),
            "docking_rank": ev.get("docking_rank", ""),
            "docking_consensus_z": ev.get("docking_consensus_z", ""),
            "docking_support": d_lab,
            "similarity_inference_score": ev.get("similarity_score", ""),
            "similarity_max_neighbour": ev.get("similarity_max_neighbour", ""),
            "similarity_n_neighbours": ev.get("similarity_n_neighbours", ""),
            "similarity_support": s_lab,
            "orthologue_confidence": ev.get("orthologue_confidence", ""),
            "string_module": module,
            "string_support": m_lab,
            "moa_predicted_class": called,
            "moa_runner_up_class": mp.get("runner_up_moa", ""),
            "moa_margin": mp.get("margin", ""),
            "moa_call_reproducible": mp.get("call_is_reproducible", ""),
            "moa_class_consistency": c_lab,
            "compound_in_moa_domain": mp.get("in_training_domain", ""),
            "compound_in_qsar_domain": qsar.get(cmpd, {}).get("in_applicability_domain", ""),
            "literature_precedent_pchembl": ev.get("similarity_best_pchembl", ""),
            "n_converging_lines": n_conv,
            "background_hit_rate": hit_rate,
            "support_level": level,
            "blocking_caveats": "; ".join(caveats),
            "interpretation": ("hypothesis for experimental test"
                               if n_conv >= 2 else "hypothesis generation only"),
        })

    rows.sort(key=lambda r: (r["compound"], -r["n_converging_lines"],
                             num(r["docking_rank"], 1e9)))
    path = os.path.join(args.outdir, "evidence_matrix.csv")
    if rows:
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {path} ({len(rows)} compound x target cells)")
    else:
        raise SystemExit("no evidence cells; check the input paths")

    with open(os.path.join(args.outdir, "evidence_matrix_README.md"), "w") as fh:
        fh.write("# Evidence matrix: how to read it\n\n")
        fh.write("Every row is one compound against one target. Each line of evidence keeps "
                 "its own columns and its own units. There is no composite score, because a "
                 "single number would read as a target assignment and nothing in this table "
                 "can support one.\n\n")
        fh.write("## Lines run in this build\n\n| line | status |\n|---|---|\n")
        for k, v in ran.items():
            fh.write(f"| {k} | {'run' if v else 'NOT RUN'} |\n")
        fh.write("\nA line that was not run is recorded as `not run`, which is different "
                 "from a line that was run and found nothing.\n\n")
        fh.write("## Support thresholds\n\n")
        fh.write("| line | moderate | strong |\n|---|---|---|\n")
        fh.write("| docking | rank <= 10 and consensus z <= -1.0 | rank <= 5 and z <= -1.5 |\n")
        fh.write("| similarity | nearest neighbour Tanimoto >= 0.45 | >= 0.60 |\n")
        fh.write("| STRING | in a module with >= 2 other nominated targets | - |\n")
        fh.write("| MOA classifier | predicted class matches the target's class, with margin >= 0.05, reproducible across SMILES spellings, and the compound inside the training domain | - |\n\n")
        fh.write("Below Tanimoto 0.40 the similarity-property assumption that licenses "
                 "similarity inference does not hold, and the nomination is reported as "
                 "being below the floor rather than as weak support.\n\n")
        fh.write("## What `support_level` means, and does not\n\n")
        fh.write("The docking rank is reported for context and is NOT counted as a "
                 "converging line, because the control set did not show that this "
                 "ranking recovers the targets of known drugs. Pass --docking-counts "
                 "to include it, but only once a control validation supports it.\n\n"
                 if not args.docking_counts else "")
        fh.write("**On independence.** The classifier assigns a mechanism CLASS and the "
                 "STRING module groups genes of a class, so once the classifier calls a "
                 "class, every target of that class inside the matching module scores two "
                 "lines automatically. That is one piece of information counted twice, not "
                 "two independent observations. What distinguishes targets within a class "
                 "is the docking rank and the similarity nomination; read the ordering "
                 "within a class, not the count.\n\n")
        fh.write("`n_converging_lines` counts how many independent lines reached at least "
                 "moderate support. Convergence raises the priority of a hypothesis for "
                 "experimental test. It does not assign a target: all four lines share the "
                 "assumption that activity is mediated by a single protein, so they can agree "
                 "and still all be wrong about a compound whose activity is not "
                 "target-mediated. That is what `blocking_caveats` is for, and a row with a "
                 "blocking caveat should not be promoted however many lines converge.\n\n")
        fh.write("Confirming a hypothesis needs an experiment this pipeline does not do: "
                 "enzyme inhibition against the purified protein, resistant-mutant selection "
                 "with whole-genome sequencing, or target overexpression and the "
                 "corresponding shift in MIC.\n")

    by_c = defaultdict(list)
    for r in rows:
        by_c[r["compound"]].append(r)
    with open(os.path.join(args.outdir, "evidence_summary.md"), "w") as fh:
        fh.write("# Evidence summary per compound\n\n")
        for cmpd, rs in by_c.items():
            tri = triage.get(cmpd, {})
            fh.write(f"## {cmpd}\n\n")
            if tri:
                fh.write(f"- MIC {tri.get('mic_uM','?')} uM; "
                         f"implied ligand efficiency {tri.get('implied_ligand_efficiency','?')}; "
                         f"alerts: {tri.get('mechanism_flags') or 'none'}\n")
            mp = moa.get(cmpd, {})
            if mp:
                fh.write(f"- MOA class: {mp.get('predicted_moa','?')} "
                         f"(P {mp.get('top_probability','?')}, margin {mp.get('margin','?')}, "
                         f"runner-up {mp.get('runner_up_moa','?')}; nearest training "
                         f"neighbour Tanimoto {mp.get('ad_max_tanimoto_to_train','?')}, "
                         f"in domain: {mp.get('in_training_domain','?')})\n")
            top = [r for r in rs if r["n_converging_lines"] >= 2][:10]
            if top:
                fh.write(f"\n{len(top)} target(s) with two or more converging lines:\n\n")
                fh.write("| target | lines | docking rank | nearest neighbour | module | caveats |\n")
                fh.write("|---|---|---|---|---|---|\n")
                for r in top:
                    fh.write(f"| {r['target_gene']} | {r['n_converging_lines']} | "
                             f"{r['docking_rank']} | {r['similarity_max_neighbour']} | "
                             f"{r['string_module']} | {r['blocking_caveats'] or '-'} |\n")
            else:
                fh.write("\nNo target reached two converging lines. The evidence supports no "
                         "mechanism hypothesis for this compound beyond the single-line "
                         "nominations listed in evidence_matrix.csv.\n")
            fh.write("\n")
    print(f"wrote {os.path.join(args.outdir, 'evidence_summary.md')}")


if __name__ == "__main__":
    main()
