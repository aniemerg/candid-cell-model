"""R-HSA-400496, PMID 2890159. Route a targeted preproGIP pulse
through the same ER Sec61 sites and signal peptidase as other cargo.
Human SPC structure S1097276521006006 supports one alternative SEC11A
or SEC11C catalytic chain with SPCS1/2/3. Use existing assembled sites,
without assigning GIP preference or a catalytic role to SPCS2.

Compare proGIP export and GIP secretion at matched precursor input
across SPC supplies. Each occupied site holds one chain and returns
once. Count one signal per processed precursor. Keep translocation
and hydrolysis distinct, buffer water and omit signal turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_progip import er
from runs.contributions.l06_cdh1_spc import active
from runs.contributions.l06_srpsec61 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GipSignalRemoval(Component):
    source = "Borrow Sec61 handoff at 1/(U T), SPC 1/T turnover and 1 U midpoint from CDH1."
    cargo: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=docking * cargo * channel,
                    per_cycle=[move(1, cargo, occupied), spend(1, channel)])
    cleave = cycle(rate=activity * enzyme * occupied / (1 * U + occupied),
                   per_cycle=[move(1, occupied, processed), form(1, signal), form(1, channel)], publish_extent=True)


cargo, occupied, signal = (cell.stock(cytosol, name, U) for name in (
    "targeted_preprogip", "sec61_preprogip", "er_gip_signal_peptide",
))
parts: tuple[Component, ...] = (
    GipSignalRemoval(cargo=cargo, channel=site, occupied=occupied, enzyme=active, processed=er, signal=signal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, occupied, signal)}
