"""Relate each release gene to a stock owner and a second HeLa panel."""

import csv
import gzip
import re
from collections import Counter, defaultdict

import numpy as np

from runs.hela_gem.files import write_csv, write_json
from runs.hela_gem.genome_input import SOURCE


def compare(rows):
    ppm = np.array([float(r["paxdb_abundance_ppm"]) for r in rows])
    copies = np.array([float(r["baseline_input_copies"]) for r in rows])
    ratios = copies / ppm
    q1, median, q3 = np.quantile(ratios, [0.25, 0.5, 0.75])
    return dict(
        pairs=len(rows),
        median_copies_per_ppm=median,
        q1_copies_per_ppm=q1,
        q3_copies_per_ppm=q3,
        within_factor_two=int(np.count_nonzero((ratios >= median / 2) & (ratios <= 2 * median))),
        log_correlation=np.corrcoef(np.log(ppm), np.log(copies))[0, 1],
    )


def protein_table(out, a, inputs):
    g = a.solver.genome
    s, e = g.s, g.sites
    with gzip.open(SOURCE / "abundance/mueller_human_gem.csv.gz", "rt") as f:
        external = {r["ensembl"]: r for r in csv.DictReader(f)}
    if external.keys() != set(s.genes):
        raise ValueError("The independent abundance table uses a different set of gene IDs")
    common = [
        r
        for r in external.values()
        if r["role"] == "overlap_reference" and r["identity_eligible"] == "true"
    ]
    strict = compare([r for r in common if r["strict_reference_eligible"] == "true"])
    scale = strict["median_copies_per_ppm"]
    # Count rules once per reaction even when a subunit participates
    # in several alternative complexes. Do not assign pooled turnover
    # to every isoform in a kinetic family.
    rules = Counter(k for rule in s.rules for k in set(re.findall(r"ENSG\d+", rule)))
    families = defaultdict(set)
    for group in a.enzymes.groups:
        for gene in group.genes:
            families[gene].add(group.family)
    used = defaultdict(set)
    with (out / "matched/full_catalysts.csv").open() as f:
        for r in csv.DictReader(f):
            if float(r["gross_pmol"]) > 1e-6:
                for k in re.findall(r"ENSG\d+", r["active_rows"]):
                    used[k].add(r["reaction_id"])
    table = []
    for i, k in enumerate(s.genes):
        m, x = s.mapping[k], external[k]
        ppm = float(x["paxdb_abundance_ppm"]) if x["paxdb_abundance_ppm"] else None
        relative = ppm * scale if ppm is not None and x["identity_eligible"] == "true" else None
        label = " | ".join(sorted(families[s.symbol[k]]))
        row = dict(
            gene_id=k,
            symbol=s.symbol[k],
            accession=m["accession"],
            protein_owner=e.owner[i],
            stock_evidence=s.measurements.get(k, {}).get("evidence", "assumed share"),
            reference_copies=e.sites[i],
            kinetic_families=label,
            host_reserved=i in e.reserved,
            additional_site_seconds_fmol_h_fed_8=(
                e.available[i] * inputs["owner_scale"][e.owner[i]]
                if not label and i not in e.reserved
                else None
            ),
            rules_in_release=rules[k],
            individually_charged_reactions=len(used[k]),
            charged_reaction_ids=" | ".join(sorted(used[k])),
            independent_ppm=ppm,
            comparison=x["role"],
            completely_resolved_group=x["primary_group_fully_resolved"],
            estimated_independent_copies_for_comparison=relative,
            reference_over_estimated=(
                e.sites[i] / relative if relative and k in s.measurements else None
            ),
        )
        table.append(row)
    write_csv(out / "genome_proteins.csv", table)
    write_json(
        out / "genome_proteins.json",
        dict(
            independent_panel="Müller et al. 2020, PaxDB 6.1 dataset 1741115303. See genome_data/abundance.",
            broader=compare(common),
            strict=strict,
            method="Median baseline input copies per molecule ppm from fully resolved overlap controls. Compare only. Never reset, add or rescale model stocks with this table.",
            interpretation="Unknown cellular copies use the scenario prior. Shared catalytic capacities remain assigned to their kinetic families. Individually charged reactions are drawn from the full allocation. A blank budget is shared or reserved. An unresolved or unavailable match is not a zero concentration.",
        ),
    )
