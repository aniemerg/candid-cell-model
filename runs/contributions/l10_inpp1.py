"""At fixed INPP5A input compare PAP clearance by BPNT1 across
INPP1 amounts. Removing its competing bisphosphate substrate can
free BPNT1 while delivering 4-phosphate to IMPA1. Each cleavage
preserves one ring and liberates one phosphate. Buffer water and Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_bpnt1 import ip2, ip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class InositolOnePhosphatase(Component):
    source = (
        "P49441 RHEA:15553 human substrate assignment PMID 8390685. "
        "Borrow calf brain Km 4-5 micromolar (PMID 2824473), taking "
        "4.5 micromolar at assumed 0.4 micromolar/U matching the "
        "BPNT1 bisphosphate midpoint. Borrow BPNT1 maximum 1/T. "
        "Ins(1,3,4)P3 was excluded from this Ins(1,4,5)P3-derived "
        "cohort; l05_inpp1 now adds it on this same enzyme pool, so "
        "the two substrates compete and no Ins(1,3,4)P3 constant is "
        "available to tell them apart."
    )
    enzyme: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(11.25 * U, within=(0.001, 1000))
    hydrolyze = cycle(rate=turnover * enzyme * bis / (km + bis),
                      per_cycle=[move(1, bis, mono), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_inpp1", U)
route = InositolOnePhosphatase(enzyme=active, bis=ip2, mono=ip, pi=phosphate_c)
# INPP1 (UniProt P49441, RHEA:15553) supplies the cytosol pool read by
# InositolOnePhosphatase.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "INPP1", active, 0.1 * U / T,
    source='Assume balanced supply at 1 U.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, Access(pool=ip2).named("inositol_14_bisphosphate_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow illustrative IMPA1 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
