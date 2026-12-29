"""PMID 24561201. Renal basolateral MAGI1 anchors both Kir4.1
channel forms. Compare potassium recycling to the pump at matched
channel inputs with different MAGI1 availability. Count free,
anchored and withdrawn channels at four KCNJ10 per homomer or
two each KCNJ10 and KCNJ16 per mixed channel. Each anchored
tetramer occupies one mobile MAGI1. Both K flows conserve K.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_igsf5 import free
from runs.contributions.l08_kir41 import homo, mixed, h_in, downhill, potassium_in, potassium_out, route
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KirAnchor(SkaPairing):
    source = (
        "Assume one accessible tail per channel, with MAGI1 "
        "association 1/(U T) and release 0.5/T as at focal adhesions."
    )


class BasolateralResidence(Component):
    source = (
        "Represent loss of basolateral localization as withdrawal "
        "of unanchored tetramers into a nonconducting reserve over "
        "5 T on average. Ignore return during the pulse. Keep "
        "l08_kir41 proton sensitivity and permeability when anchored."
    )
    mobile: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mixed_mobile: Stock = reads_amount(U)
    mixed_reserve: Stock = reads_amount(U)
    mixed_held: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    departure = parameter(0.2 / T, nonnegative=True)
    withdraw = flow(source=mobile, target=reserve, rate=departure * mobile, publish_total=True)
    withdraw_pair = flow(source=mixed_mobile, target=mixed_reserve, rate=departure * mixed_mobile, publish_total=True)
    _rate = route.permeability * (held / (1 + protons / (25 * U)) + mixed_held / (1 + protons / (1 * U)))
    enter = flow(source=outside, target=inside, rate=_rate * downhill.of(outside, inside),
                 publish_total=True)
    leave = flow(source=inside, target=outside, rate=0.5 * _rate * downhill.of(inside, outside),
                 publish_total=True)


anchored, paired, reserve, internal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "magi1_kir41", "magi1_kir41_kir51", "withdrawn_kir41", "withdrawn_kir41_kir51",
))
parts: tuple[Component, ...] = (
    *(part for channel, retained, label in (
        (homo, anchored, "kir41"),
        (mixed, paired, "kir41_kir51"),
    ) for part in (
        KirAnchor(first=free, second=channel, pair=retained).named(label + "_magi1"),
        Access(pool=channel).named(label + "_mobile_access"),
    )),
    BasolateralResidence(mobile=homo, reserve=reserve, held=anchored, mixed_mobile=mixed,
                         mixed_reserve=internal, mixed_held=paired, protons=h_in,
                         inside=potassium_in, outside=potassium_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
