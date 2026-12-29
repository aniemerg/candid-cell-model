"""Illustrative HSPA8 demand from a closed cohort of cytosolic clients."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Refolding(Component):
    source = (
        "R03 P11142 (HSPA8) rows 161252 (cytosol, IDA), 161185 (ATP-dependent "
        "chaperone, TAS), 161160 (ATP hydrolysis, EXP), 161198–9 (refolding, IDA). "
        "Assume one ATP equivalent per restored generic client. Collapse retries, "
        "chaperone availability and cofactors into a synthetic rate. Water, "
        "phosphate and protons are outside the nucleotide balance."
    )
    unfolded: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    recover = cycle(
        rate=activity * unfolded * atp,
        per_cycle=[spend(1, unfolded), spend(1, atp), form(1, restored), form(1, adp)],
        publish_extent=True,
    )


unfolded = cell.stock(cytosol, "hspa8_unfolded_clients", U)
restored = cell.stock(cytosol, "hspa8_restored_clients", U)
refolding = Refolding(unfolded=unfolded, restored=restored, atp=atp_c, adp=adp_c).named("hspa8")
parts: tuple[Component, ...] = (refolding,)
# Synthetic pulse of two clients, neither yet recovered. No background cohort counted.
start: dict[Stock, Quantity] = {unfolded: 2 * U, restored: 0 * U}
