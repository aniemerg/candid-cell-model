"""R-HSA-901006. Temporarily retain the diglucosylated ER CDH1 pool.

PMID 18524852 and doi:10.2183/pjab.90.67 Fig 1B. Frontal affinity
chromatography gives human malectin Ka 1.97e5 per molar for labeled
Glc2Man9GlcNAc2, equivalent to Kd about 5.08 micromolar. Select that
glycoform between MOGS and GANAB/PRKCSH. No binding assigned to G3
or G1. Assume an accessible sentinel glycan without classifying CDH1
as misfolded. Ignore RPN1-assisted sorting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_mogs import diglucosylated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MalectinRetention(Component):
    source = (
        "Assume 5 micromolar per U of exposed luminal sites and 1 T "
        "capture at unit partner. Use isolated glycan Kd to set off "
        "rate. Allow two unit demands. Require release for trimming, "
        "with no irreversible sequestration."
    )
    free: Stock = reads_amount(U)
    glycan: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter((1e6 / 1.97e5 / 5) / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    enzyme_access = share(free, capacity=limit * free, grant=proportional)
    glycan_access = share(glycan, capacity=limit * glycan, grant=proportional)
    bind = cycle(rate=capture * free * glycan,
                 per_cycle=[move(1, glycan, held), spend(1, free)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, glycan), form(1, free)])


free = cell.stock(cytosol, "er_available_malectin", U)
held = cell.stock(cytosol, "er_malectin_glc2man9_cdh1", U)
route = MalectinRetention(free=free, glycan=diglucosylated, held=held)
# Hepatocyte 2.48e6 copies (PMID 35579278) and 344.564/364.536 h
# half-lives (PMID 29449567) cannot set free ER abundance or T.
parts: tuple[Component, ...] = (
    route,
    synthesis(free, 0.1 * U / T, source="Assume balanced ER delivery at unit free lectin."),
    degradation(free, 0.1 / T, source="Borrow MOGS 10 T lifetime while unoccupied."),
)
# At matched G3 CDH1 input vary malectin and compare early calnexin
# occupancy and ADPGK sugar availability. Held carries one lectin,
# one CDH1 and two glucose residues yet to be released.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
