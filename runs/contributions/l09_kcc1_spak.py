"""Phospho-SPAK shuts KCC1 down while it turns NKCC1 on.

Q9UP95, PMID 34031912 (PMC8280820), cryo-EM of human KCC1 and KCC3b with
oocyte transport assays: the K-Cl effluxers KCC1 to KCC4 are inhibited by
phosphorylation, unlike the Na-coupled importers. The canonical sites of
KCC1 are Thr926 and Thr983, and its N terminus carries the OSR1-binding
H/RFXV motif at residues 3 to 6. A phospho-mimetic transporter is caught
in an inward-facing state whose ion path is blocked by the N terminus, and
the non-phosphorylated KCC1 variant transports under isotonic conditions.

l08_wnk3 already primes SPAK and uses it to turn on NKCC1. The surface KCC1
of l09_kcc1 had no inhibited state. Add one, marked by the same active
phospho-SPAK. So one kinase pool now raises Na-K-2Cl uptake and lowers K-Cl
efflux together, which is the cell-shrinkage direction, and the two
transporters compete for the same cytosolic potassium and chloride.

Conditional on the optional WNK3 and KCC1 pulses, both zero by default.
Compare cytosolic chloride and potassium with the marking rate on and off at
a matched surface KCC1 and SPAK input. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_wnk3 import kinase
from runs.contributions.l09_kcc1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EffluxerInhibition(Component):
    source = (
        "PMID 34031912 for the sites, the direction and the blocked inward "
        "state. No rate is given. Borrow the pooled three-transfer rate of "
        "l08_wnk3 on NKCC1, (1/3)/(U² T) at unit kinase and ATP, for two "
        "transfers here, with two ATP spent. Assume full inhibition of the "
        "marked form and a 5 T mark lifetime with the phosphatase lumped "
        "and buffered, longer than the 2 T assumed for GSK3B Ser9 since no "
        "KCC phosphatase is named. Whether SPAK or OSR1 acts on KCC1 in a "
        "cell is not resolved; the motif binds OSR1."
    )
    enzyme: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter((1 / 3) / (U * U * T), nonnegative=True)
    reset = parameter(0.2 / T, nonnegative=True)
    inhibit = cycle(rate=activity * enzyme * transporter * donor,
                    per_cycle=[move(1, transporter, marked), move(2, donor, spent)],
                    publish_extent=True)
    restore = cycle(rate=reset * marked,
                    per_cycle=[move(1, marked, transporter), form(2, pi)], publish_extent=True)


marked = cell.stock(cytosol, "surface_kcc1_pt926_pt983", U)
parts: tuple[Component, ...] = (
    EffluxerInhibition(enzyme=kinase, transporter=active, marked=marked, donor=atp_c,
                       spent=adp_c, pi=phosphate_c).named("l09_kcc1_spak_inhibition"),
    Access(pool=marked).named("l09_kcc1_phospho_access"),
    degradation(marked, 0.05 / T, source="Match the 20 T surface lifetime of active KCC1 in l09_kcc1."),
)
# Count each marked unit in the KCC1 surface total and its two phosphates
# with it until they are returned.
start: dict[Stock, Quantity] = {marked: 0 * U}
