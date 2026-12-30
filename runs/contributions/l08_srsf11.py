"""Optional MAPT nuclear pulse with two exportable products.

Q05519 row 371665 and human tau reporter study PMID 16943417 support
SRSF11 repression of exon 10 inclusion. Compare equal positive precursor
pulses with and without SRSF11. Follow 3R versus 4R supply and concurrent
ACTB recognition via the residence time of U1. Stop this cohort before
carrier capture. Count one RNA and one U1 per engaged complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_u1 import free_u1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MaptDecision(Component):
    source = (
        "Borrow l03_srsf8 one U1 model and balanced basal choices. "
        "Assume rapid factor equilibration, half-maximal repression at "
        "1 U, and unchanged bypass rate. Other splice factors buffered. "
        "Treat each event as one completed message irrespective of length."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    capture = parameter(4 / (U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * precursor * particle,
        per_cycle=[spend(1, precursor), spend(1, particle), form(1, engaged)],
    )
    include = cycle(
        rate=basal * engaged * half / (half + factor),
        per_cycle=[spend(1, engaged), form(1, particle), form(1, four)], publish_extent=True,
    )
    skip = cycle(
        rate=basal * engaged,
        per_cycle=[spend(1, engaged), form(1, particle), form(1, three)], publish_extent=True,
    )


factor = cell.stock(nucleus, "active_srsf11", U)
precursor = cell.stock(nucleus, "mapt_precursor", U)
engaged = cell.stock(nucleus, "mapt_u1", U)
three = cell.stock(nucleus, "mapt_3r_mature", U)
four = cell.stock(nucleus, "mapt_4r_mature", U)
choice = MaptDecision(factor=factor, precursor=precursor, particle=free_u1,
                      engaged=engaged, three=three, four=four)
supply = synthesis(factor, 0.05 * U / T, source="Assume balanced supply at 1 U.")
loss = degradation(factor, 0.05 / T, source="Borrow SRSF8 active lifetime of 20 T.")
parts: tuple[Component, ...] = (choice, supply, loss)
start: dict[Stock, Quantity] = {
    factor: 1 * U, precursor: 0 * U, engaged: 0 * U, three: 0 * U, four: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_srsf11 = measured_lifetime("SRSF11", factor)
parts = life_srsf11.renew(parts)
start.update(life_srsf11.start)
