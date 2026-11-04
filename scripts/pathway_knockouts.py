#!/usr/bin/env python3
"""
Strict pathway knockouts on a strain's curated model: which reactions does
the FBA growth on glucose / glyoxylate / rhamnose actually depend on?

Knockout sets (all on the curated model, FBA only, no gap-filling afterwards):
  A  reactions added by curate_model.py (glyoxylate transport, exchange)
  B  the glyoxylate route found in the flux trace, step by step
  C  the glyoxylate shunt (ICL, MALS)
  D  the rhamnose pathway, step by step (mirror of B)
  E  every gene of the glc and rha operons on its own
  F  all glc genes, all rha genes, and both operons together
Sets A-D name reactions directly. Sets E and F name genes; each gene set is
turned into reactions with the iML1515 gene-protein-reaction (GPR) rules
(`and` = complex, `or` = isozymes), exactly as in knockout_flagged_genes.py.
Operon genes that are not in iML1515 (regulators, e.g. rhaS) remove nothing.

A knockout sets the bounds of each removed reaction to (0, 0) for the run
(the model itself is not changed). Reactions that are not in the model are
listed in `reactions_not_in_model` and are not removed.

Output: one row per knockout set and substrate, plus a `baseline` set with no
knockout (and a no-carbon negative control). Besides the growth rate, every
row records what the FBA reads, so that identical numbers can be traced:
  uptake_bound      the uptake bound set on the carbon source exchange
  uptake_flux       the uptake flux at the optimum (baseline and knockout)
  baseline_flux_of_removed
                    flux of each removed reaction in the baseline solution
                    (a reaction with zero baseline flux cannot change growth)
  reactions_kept_by_isozyme
                    gene sets only: reactions whose GPR mentions a knocked-out
                    gene but is still satisfied (an isozyme or subunit remains)
  status            solver status; "infeasible" means no flux distribution
                    meets the model's constraints (e.g. maintenance cannot be
                    paid without a carbon source) and is counted as no growth
  rel_change_pct    relative growth change against the baseline, always
                    reported; `label` applies REL_THRESHOLD (1%) to it;
                    `any_change` is yes when the growth differs at all
                    (relative tolerance ANY_CHANGE_TOL)
"""
import argparse
import ast
import csv
import gzip
import json
import sys
import warnings

import cobra

from fba_media_test import CARBON_SOURCES, M9_BASE
from knockout_flagged_genes import load_rules, reactions_lost

SUBSTRATES = ["glucose", "glyoxylate", "rhamnose"]  # glucose = positive control
REL_THRESHOLD = 0.01     # relative growth change that counts as a change (1%)
GROWTH_ZERO = 1e-6       # growth at or below this is "no growth"
ANY_CHANGE_TOL = 1e-9    # relative tolerance for "any change at all"

# (set_id, group, description, reactions)
REACTION_SETS = [
    ("A1_GLXt2r", "A_curation", "glyoxylate transport added by curation", ["GLXt2r"]),
    ("A2_EX_glx_e", "A_curation", "glyoxylate exchange added by curation", ["EX_glx_e"]),
    ("A3_transport_and_exchange", "A_curation", "both reactions added by curation",
     ["GLXt2r", "EX_glx_e"]),
    ("B1_GLXCL", "B_glyoxylate_route", "glyoxylate carboligase", ["GLXCL"]),
    ("B2_TRSARr", "B_glyoxylate_route",
     "tartronate semialdehyde to glycerate, directly", ["TRSARr"]),
    ("B3_HPYRI", "B_glyoxylate_route",
     "hydroxypyruvate isomerase (hydroxypyruvate branch, step 1)", ["HPYRI"]),
    ("B4_HPYRRx", "B_glyoxylate_route",
     "hydroxypyruvate reductase (hydroxypyruvate branch, step 2)", ["HPYRRx"]),
    ("B5_GLYCK", "B_glyoxylate_route", "glycerate kinase (to 3PG)", ["GLYCK"]),
    ("B6_GLYCK2", "B_glyoxylate_route", "glycerate kinase (to 2PG)", ["GLYCK2"]),
    ("B7_HPYRI_TRSARr", "B_glyoxylate_route",
     "both ways out of tartronate semialdehyde", ["HPYRI", "TRSARr"]),
    ("B8_HPYRI_HPYRRx", "B_glyoxylate_route",
     "the whole hydroxypyruvate branch", ["HPYRI", "HPYRRx"]),
    ("B9_GLYCK_GLYCK2", "B_glyoxylate_route", "both glycerate kinases", ["GLYCK", "GLYCK2"]),
    ("C1_ICL", "C_shunt", "isocitrate lyase", ["ICL"]),
    ("C2_MALS", "C_shunt", "malate synthase", ["MALS"]),
    ("C3_ICL_MALS", "C_shunt", "isocitrate lyase and malate synthase", ["ICL", "MALS"]),
    ("D1_EX_rmn_e", "D_rhamnose_route", "rhamnose exchange", ["EX_rmn_e"]),
    ("D2_RMNtex", "D_rhamnose_route", "rhamnose diffusion to the periplasm", ["RMNtex"]),
    ("D3_RMNtpp", "D_rhamnose_route", "rhamnose proton symport (rhaT)", ["RMNtpp"]),
    ("D4_RMI", "D_rhamnose_route", "rhamnose isomerase (rhaA)", ["RMI"]),
    ("D5_RMK", "D_rhamnose_route", "rhamnulokinase (rhaB)", ["RMK"]),
    ("D6_RMPA", "D_rhamnose_route", "rhamnulose-1-phosphate aldolase (rhaD)", ["RMPA"]),
    ("D7_rhamnose_pathway", "D_rhamnose_route",
     "transport and the three catabolic steps", ["RMNtex", "RMNtpp", "RMI", "RMK", "RMPA"]),
]


def read_operon_genes(faa_path):
    """files/rha_glc_genes.faa (headers '>glcA|NP_...') -> {'glc': [...], 'rha': [...]}."""
    operons = {"glc": [], "rha": []}
    with open(faa_path) as f:
        for line in f:
            if line.startswith(">"):
                symbol = line[1:].split("|")[0].strip()
                for prefix in operons:
                    if symbol.startswith(prefix):
                        operons[prefix].append(symbol)
    for prefix, genes in operons.items():
        if not genes:
            sys.exit(f"error: no {prefix}* genes found in {faa_path}")
    return operons


def load_gene_ids(path):
    """iML1515 JSON (gz ok) -> {gene symbol: gene id (b-number)}."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        model = json.load(f)
    return {g.get("name", ""): g["id"] for g in model["genes"] if g.get("name")}


def run_fba(model, substrate, remove_ids):
    """FBA on M9 + one carbon source with `remove_ids` closed. Returns a dict."""
    carbon = CARBON_SOURCES[substrate]
    medium = {k: v for k, v in {**M9_BASE, **carbon}.items() if model.reactions.has_id(k)}
    with model:  # bounds revert afterwards
        model.medium = medium
        for rid in remove_ids:
            model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        with warnings.catch_warnings():  # an infeasible knockout is reported in `status`
            warnings.simplefilter("ignore")
            sol = model.optimize()
    ok = sol.status == "optimal"
    ex_id = next(iter(carbon), None)
    uptake = None
    if ok and ex_id and model.reactions.has_id(ex_id):
        uptake = -sol.fluxes[ex_id]
    return {"growth": sol.objective_value if ok else 0.0,
            "status": sol.status,
            "uptake": uptake,
            "fluxes": sol.fluxes if ok else None}


def rel_change(base, new):
    return None if base <= GROWTH_ZERO else (new - base) / base


def label(base, new):
    if base <= GROWTH_ZERO:
        return "n/a (no baseline growth)"
    if new <= GROWTH_ZERO:
        return "no growth"
    rel = (new - base) / base
    if abs(rel) < REL_THRESHOLD:
        return "none"
    return "reduced" if rel < 0 else "increased"


def fmt(x, nd=10):
    return "" if x is None else f"{x:.{nd}f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True, help="curated strain model (.xml)")
    ap.add_argument("--iml1515-json", required=True, help="iML1515 JSON (gz ok), for the GPR rules")
    ap.add_argument("--operon-genes", required=True,
                    help="files/rha_glc_genes.faa (defines the glc and rha operon genes)")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    model = cobra.io.read_sbml_model(args.model)
    in_model = {r.id for r in model.reactions}

    # iML1515 GPR lookups (same construction as knockout_flagged_genes.py)
    rules = load_rules(args.iml1515_json)
    gene_to_rxns = {}
    for rid, rule in rules.items():
        for node in ast.walk(ast.parse(rule, mode="eval")):
            if isinstance(node, ast.Name):
                gene_to_rxns.setdefault(node.id, set()).add(rid)
    symbol_to_id = load_gene_ids(args.iml1515_json)
    operons = read_operon_genes(args.operon_genes)

    # gene sets -> (set_id, group, description, genes)
    gene_sets = []
    for prefix in ("glc", "rha"):
        for sym in operons[prefix]:
            gene_sets.append((f"E_{sym}", "E_operon_gene", f"{sym} alone", [sym]))
    glc, rha = operons["glc"], operons["rha"]
    gene_sets += [
        ("F1_glc_operon", "F_operon", "all glc operon genes: " + ",".join(glc), glc),
        ("F2_rha_operon", "F_operon", "all rha operon genes: " + ",".join(rha), rha),
        ("F3_both_operons", "F_operon", "glc and rha operons together", glc + rha),
    ]

    # baseline, once per substrate (plus the no-carbon negative control)
    base = {s: run_fba(model, s, []) for s in SUBSTRATES + ["no_carbon"]}
    print("baseline: " + ", ".join(
        f"{s}={base[s]['growth']:.6f}" + (f" (uptake {base[s]['uptake']:.4f})"
                                         if base[s]['uptake'] is not None else "")
        for s in SUBSTRATES + ["no_carbon"]))
    if base["glucose"]["growth"] <= GROWTH_ZERO:
        sys.exit("baseline model does not grow on glucose - check the model before interpreting knockouts")
    if base["no_carbon"]["growth"] > GROWTH_ZERO:
        print("  [warn] the no-carbon negative control grows in the baseline", file=sys.stderr)
    missing_ex = [k for k in M9_BASE if k not in in_model]
    if missing_ex:
        print(f"  [warn] M9 exchanges not in model: {','.join(missing_ex)}", file=sys.stderr)

    cols = ["set_id", "group", "description", "knocked_out", "genes_in_iML1515",
            "reactions_requested", "reactions_removed", "reactions_not_in_model",
            "reactions_kept_by_isozyme", "substrate", "uptake_exchange", "uptake_bound", "uptake_flux_baseline",
            "uptake_flux", "baseline_growth", "growth", "rel_change_pct", "label",
            "any_change", "baseline_flux_of_removed", "status"]
    rows = []

    def add_rows(set_id, group, desc, knocked, gene_info, requested, substrates, kept=()):
        removed = sorted(r for r in requested if r in in_model)
        absent = sorted(r for r in requested if r not in in_model)
        for s in substrates:
            b = base[s]
            run = b if not removed else run_fba(model, s, removed)
            ex_id = next(iter(CARBON_SOURCES[s]), "")
            bound = CARBON_SOURCES[s].get(ex_id, "") if ex_id else ""
            rel = rel_change(b["growth"], run["growth"])
            flux_removed = ";".join(
                f"{r}={b['fluxes'][r]:.6g}" for r in removed) if b["fluxes"] is not None else ""
            any_change = abs(run["growth"] - b["growth"]) > ANY_CHANGE_TOL * max(1.0, abs(b["growth"]))
            rows.append([
                set_id, group, desc, knocked, gene_info, ";".join(sorted(requested)),
                ";".join(removed), ";".join(absent), ";".join(sorted(kept)), s, ex_id, bound,
                fmt(b["uptake"]), fmt(run["uptake"]), fmt(b["growth"]), fmt(run["growth"]),
                "" if rel is None else f"{rel * 100:.6f}", label(b["growth"], run["growth"]),
                "yes" if any_change else "no", flux_removed, run["status"]])

    add_rows("baseline", "baseline", "curated model, no knockout", "-", "", [],
             SUBSTRATES + ["no_carbon"])
    for set_id, group, desc, reactions in REACTION_SETS:
        add_rows(set_id, group, desc, ";".join(reactions), "", set(reactions), SUBSTRATES)
    for set_id, group, desc, genes in gene_sets:
        ids = {symbol_to_id[g] for g in genes if g in symbol_to_id}
        info = ";".join(f"{g}={symbol_to_id.get(g, 'not in iML1515')}" for g in genes)
        lost = reactions_lost(rules, gene_to_rxns, ids)
        touched = set().union(*(gene_to_rxns.get(g, set()) for g in ids)) if ids else set()
        add_rows(set_id, group, desc, ";".join(genes), info, lost, SUBSTRATES,
                 kept=touched - lost)  # rule mentions the gene but is still satisfied

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)

    # compact log: one line per set
    by_set = {}
    for r in rows:
        by_set.setdefault(r[0], {})[r[9]] = r[17]
    print(f"{'set':32} " + " ".join(f"{s:>12}" for s in SUBSTRATES))
    for set_id, res in by_set.items():
        print(f"{set_id:32} " + " ".join(f"{res.get(s, ''):>12}" for s in SUBSTRATES))
    n_absent = sum(1 for r in rows if r[7] and r[9] == "glucose")
    if n_absent:
        print(f"{n_absent} knockout set(s) name reactions that are not in this model "
              f"(see reactions_not_in_model)", file=sys.stderr)


if __name__ == "__main__":
    main()

