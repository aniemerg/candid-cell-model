"""PMC4244203 human liver cells. Compare PDPK1 activation of AKT1
and eIF4B marking at matched PIP3 across LANCL2 inputs. Count one
dephosphorylated AKT1 per complex. Release the scaffold intact on
Ser473 transfer and reuse the existing primed intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_clk2 import inactive
from runs.contributions.l05_ins_eif4b import primed, mtorc2
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LanclContact(SkaPairing):
    source = (
        "PMC4244203 LANCL2 binds AKT and mTORC2. Assume prelocalized "
        "LANCL2 captures AKT1 first, 1/(U T) capture and 0.5/T escape. "
        "Keep endolysosomal PI5P separate from surface lipids."
    )


class AssistedPriming(Component):
    source = (
        "Assume a twofold effective encounter gain for presented AKT1 "
        "over l05_ins_eif4b basal 1/(U² T), with identical 0.5 U "
        "PIP3 half-response and unsaturated kinase. No PDPK1 effect."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(2 / (U * U * T), nonnegative=True)
    prime = cycle(rate=rate * kinase * bound * atp * signal / (0.5 * U + signal),
                  per_cycle=[move(1, bound, product), form(1, scaffold), move(1, atp, adp)],
                  publish_extent=True)


free = cell.stock(cytosol, "available_lancl2", U)
bound = cell.stock(cytosol, "lancl2_akt1", U)
parts: tuple[Component, ...] = (
    LanclContact(first=free, second=inactive, pair=bound),
    Access(pool=inactive).named("bare_akt1_access"),
    Access(pool=bound).named("lancl2_akt1_access"),
    AssistedPriming(kinase=mtorc2, signal=pip3, bound=bound, scaffold=free,
                    product=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
