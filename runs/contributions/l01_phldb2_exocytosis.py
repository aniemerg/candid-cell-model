"""PMID 24859005. In migrating epithelial cells LL5beta and
CLASPs support microtubule capture and localized exocytosis near
focal adhesions. Follow the Rab6-positive membrane pulse to shared
exocyst docking. Vary LL5beta and compare SNARE demand and mobile
Rab6A available to GARP. No direct stress-fiber disassembly assigned.

Each waiting unit holds one vesicle and one Rab6A-GTP. Docking
restores the free switch and passes the same vesicle to ordinary
fusion. The occupied cortical tip remains a reusable location.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_phldb2 import protected
from runs.contributions.l01_erc1 import protected as clustered
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_exocyst import mobile, free, held
from runs.contributions.l11_ric1 import mobile as rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabSixCarrier(SkaPairing):
    source = (
        "Assume a mobile Rab6A patch labels one existing secretory "
        "vesicle. Borrow 1/(U T) encounter and 0.5/T escape. "
        "Use a polarized context with other Rab6 routes competing."
    )


class AdhesionDelivery(Component):
    source = (
        "Assume protected LL5beta tips with or without ELKS provide "
        "equivalent access. Use 1 U half saturation and twice the "
        "basal docking coefficient at saturation. Pool short-range "
        "delivery into tethering and leave Rab hydrolysis separate."
    )
    simple: Stock = reads_amount(U)
    organized: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    _tips = simple + organized
    dock = cycle(rate=capture * carrier * tether * _tips / (1 * U + _tips),
                 per_cycle=[move(1, carrier, docked), spend(1, tether), form(1, released)],
                 publish_extent=True)


carrier = cell.stock(cytosol, "rab6a_gtp_secretory_membrane", U)
parts: tuple[Component, ...] = (
    RabSixCarrier(first=rab, second=mobile, pair=carrier),
    Access(pool=mobile).named("secretory_membrane_access"),
    Access(pool=carrier).named("rab6_secretory_access"),
    AdhesionDelivery(simple=protected, organized=clustered, carrier=carrier,
                     tether=free, docked=held, released=rab),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
