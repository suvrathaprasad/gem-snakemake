"""Final list of candidate metabolic genes for a group of strains.

Reads the per-strain metabolic gene scan tables and the per-strain BUSCO
results and writes one short list: the iML1515 metabolic genes that are
absent or disrupted in at least a given fraction of the usable strains.

Usage:
  candidate_gene_list.py --out candidate_gene_list.tsv --qc-out strain_qc.tsv \
      --scan NAME1 scan1.tsv --scan NAME2 scan2.tsv ... \
      --busco NAME1 busco_dir1 --busco NAME2 busco_dir2 ... \
      [--min-busco 90] [--min-fraction 0.5]

Steps:
  1. Assembly quality gate. A strain is used only if its BUSCO "complete"
     percentage (single + duplicated) is at least --min-busco (default 90).
     Dropped strains are listed in the QC table and on stderr, and do not count
     in any total below. A strain whose BUSCO summary cannot be read stops the
     run: its quality is unknown.
  2. A gene counts as flagged in a strain when its call is "absent" or
     "disrupted" in {sample}.metabolic_gene_scan.tsv.
  3. A gene is kept when it is flagged in at least --min-fraction of the usable
     strains (default 0.5, i.e. half or more).

Columns of the list (one row per kept gene):
  gene, symbol           iML1515 gene (b-number) and its name
  subsystems, reactions_iML1515   what the gene is annotated to do in iML1515
  n_strains_flagged, n_strains_total, fraction_flagged
  n_absent, n_disrupted  how the flagged calls split
  n_clear_calls          flagged strains with a high-confidence call that is
                         not truncated. A truncated hit can be a real
                         pseudogene or a gene-calling split; confidence is low
                         for a weak hit or a hit shared with other reference
                         genes (same rule as knockout_flagged_genes.py).
  in_all_strains         yes when flagged in every usable strain. In a group of
                         related strains this is often a difference between the
                         reference (K-12) and the group, not a finding about
                         the group. These rows are marked, not removed.
  strains_flagged        names of the flagged strains

Rows are sorted by fraction flagged (most first), then clear calls (most
first), then gene. The model branch is not needed: no growth effects are
reported. The thresholds are choices, not validated cut-offs.
"""
import argparse
import csv
import glob
import os
import re
import sys


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def busco_complete(busco_dir):
    """BUSCO result of one strain from short_summary*.txt, or None."""
    matches = glob.glob(os.path.join(busco_dir, "short_summary*.txt"))
    if not matches:
        return None
    with open(matches[0]) as fh:
        text = fh.read()
    m = re.search(
        r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)",
        text,
    )
    if not m:
        return None
    complete, single, dup, frag, missing, n = m.groups()
    return {"complete": float(complete), "fragmented": float(frag),
            "missing": float(missing), "n": int(n)}


def confidence(row):
    """low = weak hit, or best-hit protein shared with other reference genes."""
    shared = row.get("n_refs_sharing_target", "")
    if row.get("detail", "").startswith("weak"):
        return "low"
    if shared not in ("", "-") and int(shared) > 1:
        return "low"
    return "high"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scan", nargs=2, action="append", required=True,
                    metavar=("NAME", "SCAN"))
    ap.add_argument("--busco", nargs=2, action="append", required=True,
                    metavar=("NAME", "BUSCO_DIR"))
    ap.add_argument("--min-busco", type=float, default=90.0,
                    help="minimum BUSCO complete percentage (default 90)")
    ap.add_argument("--min-fraction", type=float, default=0.5,
                    help="minimum fraction of usable strains flagged (default 0.5)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--qc-out", required=True)
    a = ap.parse_args()

    names = [s[0] for s in a.scan]
    if len(set(names)) != len(names):
        sys.exit("error: strain names must be unique")
    busco_dirs = dict(a.busco)
    if set(busco_dirs) != set(names):
        sys.exit("error: --scan and --busco must name the same strains; "
                 f"only in --scan: {sorted(set(names) - set(busco_dirs))}, "
                 f"only in --busco: {sorted(set(busco_dirs) - set(names))}")

    # 1. quality gate
    qc, kept, dropped = [], [], []
    for n in names:
        b = busco_complete(busco_dirs[n])
        if b is None:
            sys.exit(f"error: {n}: cannot read a BUSCO summary in {busco_dirs[n]}; "
                     "the assembly quality is unknown")
        ok = b["complete"] >= a.min_busco
        (kept if ok else dropped).append(n)
        qc.append({"strain": n, "busco_complete": f"{b['complete']:.1f}",
                   "busco_fragmented": f"{b['fragmented']:.1f}",
                   "busco_missing": f"{b['missing']:.1f}",
                   "used": "yes" if ok else "no"})
    with open(a.qc_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc[0]), delimiter="\t")
        w.writeheader()
        w.writerows(qc)
    for n in dropped:
        print(f"dropped {n}: BUSCO complete below {a.min_busco:g}%", file=sys.stderr)
    if len(kept) < 2:
        sys.exit(f"error: only {len(kept)} strain(s) pass the BUSCO threshold; "
                 "a list across strains needs at least 2")

    # 2. flagged genes per usable strain
    scans = {n: {r["gene"]: r for r in read_tsv(p)} for n, p in a.scan if n in kept}
    genes = set().union(*(set(s) for s in scans.values()))
    total = len(kept)
    need = a.min_fraction * total

    # 3. one row per gene reaching the cut-off
    rows = []
    for gene in genes:
        flagged = [n for n in kept
                   if scans[n].get(gene, {}).get("call") in ("absent", "disrupted")]
        if not flagged or len(flagged) < need - 1e-9:
            continue
        ref = next(scans[n][gene] for n in kept if gene in scans[n])
        calls = [scans[n][gene] for n in flagged]
        clear = sum(1 for r in calls
                    if confidence(r) == "high" and not r.get("detail", "").startswith("truncated"))
        rows.append({
            "gene": gene,
            "symbol": ref["symbol"],
            "subsystems": ref["subsystems"],
            "reactions_iML1515": ref["reactions"],
            "n_strains_flagged": len(flagged),
            "n_strains_total": total,
            "fraction_flagged": f"{len(flagged) / total:.2f}",
            "n_absent": sum(r["call"] == "absent" for r in calls),
            "n_disrupted": sum(r["call"] == "disrupted" for r in calls),
            "n_clear_calls": clear,
            "in_all_strains": "yes" if len(flagged) == total else "no",
            "strains_flagged": "; ".join(flagged),
        })
    rows.sort(key=lambda r: (-r["n_strains_flagged"], -r["n_clear_calls"], r["gene"]))

    head = ["gene", "symbol", "subsystems", "reactions_iML1515", "n_strains_flagged",
            "n_strains_total", "fraction_flagged", "n_absent", "n_disrupted",
            "n_clear_calls", "in_all_strains", "strains_flagged"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=head, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    shared = sum(r["in_all_strains"] == "yes" for r in rows)
    print(f"{len(kept)} of {len(names)} strains used (BUSCO complete >= {a.min_busco:g}%); "
          f"{len(rows)} genes flagged in >= {a.min_fraction:g} of them "
          f"({shared} in every strain) -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()

