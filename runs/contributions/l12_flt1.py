"""One stimulated FLT1 pulse recruits and modifies PLCγ1.

R03 P17948 189830 (TAS, EC 2.7.10.1). PMID 9299537: biochemical
association with phosphorylated Tyr1169 and phosphorylation of PLCγ
in Flt-1-expressing NIH3T3 cells. Model one accessible site per active
dimer. Assume direct transfer to recruited PLCγ1. This effective step
does not distinguish intermediary kinases. Follow the first marking
only, without phosphatases. l12_itpkb consumes lipid using the marked pool.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FltRecruitment(Component):
    source = (
        "Assume active ligand-bound FLT1 pulse already dimerized. Ignore "
        "receptor internalization during initial recruitment. One ATP per "
        "effective phosphate installed. Assume 1 T for either phosphorylation "
        "at 1 U ATP. Allow equal hazards for escape and productive transfer "
        "from a docked complex. Retain receptor phosphate on product release."
    )
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(docked, capacity=ceiling * docked, grant=proportional)
    clients = share(free, capacity=ceiling * free, grant=proportional)
    priming = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=priming * receptor * atp,
                  per_cycle=[spend(1, receptor), spend(1, atp), form(1, marked), form(1, adp)],
                  publish_extent=True)
    bind = cycle(rate=capture * marked * free,
                 per_cycle=[spend(1, marked), spend(1, free), form(1, docked)])
    escape = cycle(rate=release * docked,
                   per_cycle=[spend(1, docked), form(1, marked), form(1, free)])
    phosphorylate = cycle(
        rate=transfer * docked * atp,
        per_cycle=[spend(1, docked), spend(1, atp), form(1, marked), form(1, product), form(1, adp)],
        publish_extent=True,
    )


receptor = cell.stock(cytosol, "stimulated_flt1_dimer", U)
marked = cell.stock(cytosol, "flt1_py1169", U)
free = cell.stock(cytosol, "plcg1_available", U)
docked = cell.stock(cytosol, "flt1_plcg1", U)
product = cell.stock(cytosol, "phosphorylated_plcg1", U)
response = FltRecruitment(receptor=receptor, marked=marked, free=free, docked=docked,
                          product=product, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    response,
    synthesis(free, 0.05 * U / T, source="Balance delivery of 1 U free PLCγ1 before signaling."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime and protection during engagement."),
)
# Add a stimulated dimer cohort. Preserve the sum of receptor, marked and docked.
start: dict[Stock, Quantity] = {
    receptor: 0 * U, marked: 0 * U, free: 1 * U, docked: 0 * U, product: 0 * U,
}
