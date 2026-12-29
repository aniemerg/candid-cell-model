"""PMID 31637240. Direct SANS interactions and altered ciliary
base distribution of IFT-B proteins in mouse photoreceptors motivate
a human photoreceptor recruitment pulse. Replace basal IFT52 input
with an inner-segment cohort. Vary SANS and follow IFT46 pairing,
IFT88 use and motor departure. Include one IFT52 and one SANS in
transit. Nuclear splice-particle SANS remains a separate population.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_ift52 import ift52
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PericiliaryDelivery(Component):
    source = (
        "Assume one mobile IFT52 per local SANS and release to the "
        "basal pool before IFT46 contact. Use the B1 assembly scale "
        "of 1/(U T) and 1 T handoff. Resolve local retention only, "
        "with permissive arrival from the inner segment."
    )
    scaffold: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=association * mobile * scaffold,
                    per_cycle=[move(1, mobile, occupied), spend(1, scaffold)])
    present = cycle(rate=handoff * occupied,
                    per_cycle=[move(1, occupied, basal), form(1, scaffold)], publish_extent=True)


sans, mobile, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "periciliary_ush1g", "inner_segment_ift52", "periciliary_sans_ift52",
))
parts: tuple[Component, ...] = (
    PericiliaryDelivery(scaffold=sans, mobile=mobile, occupied=held, basal=ift52),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
