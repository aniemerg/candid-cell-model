"""PMID 18827015, KASH interaction and ER redistribution of
nesprin-3α in mouse fibroblasts lacking torsinA. Model a conditional
human fibroblast pulse. Assume mobile torsinA following LULL1
release biases capture of ER nesprin at the outer nuclear membrane.
Use the continuous lumen of l11_lull1. Only the KASH tail contacts
torsinA, with plectin on the opposite membrane face.

Replace an equal l12_linc SYNE3 preload with ER supply. Vary LULL1
and compare SUN1 node formation and inner-membrane torsin arrival.
Every intermediate retains one of each protein. Count six SYNE3
per complete LINC node. Liver values do not calibrate this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lull1 import mobile
from runs.contributions.l12_linc import syne
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalContact(BAF45Binding):
    source = (
        "Assume one accessible torsin per KASH tail near the "
        "envelope with 1/(U T) encounter and 2 T dwell before "
        "return to the ER."
    )


class EnvelopeHandoff(Component):
    source = (
        "Use 0.5/T diffusion-limited handoff as for l11_lull1. "
        "No independent ATP hydrolysis or active transport assigned. "
        "Assume complete release of torsin before SUN1 engagement."
    )
    held: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    handoff = cycle(rate=rate * held, per_cycle=[move(1, held, arrived), form(1, released)],
                    publish_extent=True)


er = cell.stock(cytosol, "er_membrane_syne3_alpha", U)
bound = cell.stock(cytosol, "luminal_torsina_syne3_kash", U)
parts: tuple[Component, ...] = (
    LuminalContact(scaffold=er, partner=mobile, assembled=bound),
    EnvelopeHandoff(held=bound, arrived=syne, released=mobile),
    Access(pool=mobile).named("mobile_torsina_access"),
    Access(pool=bound).named("torsina_syne3_access"),
)
start: dict[Stock, Quantity] = {er: 0 * U, bound: 0 * U}
