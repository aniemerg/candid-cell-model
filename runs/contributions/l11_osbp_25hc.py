"""Compare cholesterol exchange and INSIG occupancy with CH25H
at fixed VAPA-OSBP. Count complex once in contact and ER sterol
balances. In an optional transfer one Golgi PI4P moves back to ER
per loaded sterol delivered, available for SAC1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l06_ch25h import ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_osbp import contact, active, pip, er_pi4p
from runs.contributions.l12_osbp import cert, er, golgi, delivery
from runs.contributions.l01_ska2 import SkaPairing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OccupyPocket(SkaPairing):
    source = (
        "PMC4714219 reports competition with cholesterol exchange "
        "and persistent contacts during 25HC exposure. Select one "
        "oxysterol per available OSBP with illustrative 1/(U T) "
        "binding and 0.5/T release to ER. Bound scaffold remains "
        "available to CERT, protected from turnover."
    )


class SterolChoice(Component):
    source = (
        "R-HSA-8868402 proposes 25HC export. PMID 24209621 supports "
        "sterol countertransport but does not establish productive "
        "25HC flux here. Leave delivery off by default. Compare with "
        "0.2/(U² T) from l11_osbp at unit ARF and PI4P. Keep the "
        "CERT enhancement from l12_osbp without repeating basal flux."
    )
    occupied: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    source_cer: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    transfer = parameter(0 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=transfer * occupied * arf * donor,
                     per_cycle=[move(1, occupied, free), form(1, product), move(1, donor, returned)],
                     publish_extent=True)
    support = flow(source=source_cer, target=destination,
                   rate=delivery.basal * carrier * source_cer * delivery.gain * arf * occupied,
                   publish_total=True)


bound = cell.stock(cytosol, "er_vapa_osbp_25hc", U)
delivered = cell.stock(cytosol, "golgi_25_hydroxycholesterol", U)
parts: tuple[Component, ...] = (
    OccupyPocket(first=contact, second=ligand, pair=bound),
    Access(pool=bound).named("osbp_25hc_access"),
    SterolChoice(occupied=bound, free=contact, arf=active, product=delivered, donor=pip,
                 returned=er_pi4p, carrier=cert, source_cer=er, destination=golgi),
)
start: dict[Stock, Quantity] = {bound: 0 * U, delivered: 0 * U}
