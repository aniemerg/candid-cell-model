"""PMID 34290239, human HCC cell association and phosphorylation
measurements. Transfer only the direction of SRSF3 dephosphorylation
to a normal nuclear compartment as a hypothesis. Direct removal of
the effective CLK mark and equivalence across sites are assumed.
PMID 17984321 supports nuclear PPM1G activity. Exchange a mobile
fraction with the existing 4E-BP1 enzyme. Only cytosolic enzyme
has supply and loss. Compare nuclear access at fixed CLK activity
for YTHDC1 capture versus cytosolic 4E-BP1 recovery. Return one Pi
per mark to the rapidly exchanging pool, buffering water and Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l04_clk_srsf3 as adaptor, l10_ppm1g as phosphatase
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AdaptorReset(Component):
    source = (
        "Assume 0.25/T entry and 1/T return giving a 1:4 nuclear "
        "to cytosolic ratio at exchange balance. Borrow 1 U midpoint "
        "and 0.5/T turnover from 4E-BP1 reset."
    )
    mobile: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(0.25 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=mobile, target=nuclear, rate=entry * mobile)
    leave = flow(source=nuclear, target=mobile, rate=exit_rate * nuclear)
    reset = cycle(rate=turnover * nuclear * marked / (1 * U + marked),
                  per_cycle=[move(1, marked, available), form(1, pi)], publish_extent=True)


nuclear = cell.stock(nucleus, "nuclear_ppm1g", U)
parts: tuple[Component, ...] = (
    Access(pool=phosphatase.active).named("mobile_ppm1g_access"),
    AdaptorReset(mobile=phosphatase.active, nuclear=nuclear, marked=adaptor.modified,
                 available=adaptor.sr.srsf3, pi=phosphatase.phosphate_c),
)
start: dict[Stock, Quantity] = {nuclear: 0 * U}
