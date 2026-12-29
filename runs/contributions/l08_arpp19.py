"""P56211. PMID 38123684 supports human PP2A:B55 occlusion
by phospho-ARPP19 and MASTL marking at Ser62. Retain one
phosphate only. doi:10.1038/s41467-021-23657-0 supports slow
dephosphorylation as a mechanism of inhibition. Select a short
mitotic pulse with active kinase supplied and a stable inhibitor
cohort. No channel regulation inferred.

At matched soluble B55 supply compare PHAX reset and PABIR1
binding while varying MASTL. Track B55 in free and both occupied
pools. Assume exclusive functional occupancy. ARPP19 is free,
marked or bound. One ATP becomes ADP per mark, one phosphate
is recovered per completed reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_phax import pp2a
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SlowB55Substrate(Component):
    source = (
        "Borrow l09_pabir1 capture at unit pools in 1 T and match "
        "marking at unit kinase and ATP. Approximate slow release "
        "as obligatory cleavage at one tenth the illustrative PHAX "
        "reset hazard at unit B55. Ignore free unmarked binding, "
        "secondary marks and water, buffer Mg and protons."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * substrate * donor,
                 per_cycle=[move(1, substrate, marked), move(1, donor, spent)], publish_extent=True)
    bind = cycle(rate=binding * marked * enzyme,
                 per_cycle=[move(1, marked, complexed), spend(1, enzyme)], publish_extent=True)
    release = cycle(rate=reset * complexed,
                    per_cycle=[move(1, complexed, substrate), form(1, enzyme), form(1, pi)],
                    publish_extent=True)


mastl, free, marked, held = states = tuple(
    cell.stock(cytosol, s, U) for s in (
        "active_mastl", "arpp19", "arpp19_pser62", "arpp19_pser62_pp2a_b55",
    )
)
parts: tuple[Component, ...] = (
    SlowB55Substrate(kinase=mastl, substrate=free, marked=marked, enzyme=pp2a,
                     complexed=held, donor=atp_c, spent=adp_c, pi=phosphate_c),
    synthesis(mastl, 0 * U / T, source="Optional competent MASTL pulse."),
    degradation(mastl, 0.05 / T, source="Assume 20 T lifetime, twice the bound residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
