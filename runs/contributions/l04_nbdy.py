"""PMID 33059440, HEK293T. NBDY interacts with EDC4 and
DCP1A. EPC2 stabilization and decapping assays motivate a positive
contribution to DCP2-dependent cap loss on this substrate only.
Model an optional decay-ready EPC2 pulse with reversible scaffold
capture. Allow slower unassisted cleavage. Compare NBDY at matched
EPC2 for ALDH2 access to EDC4 and XRN1. Each occupied scaffold
holds one of each partner. Each cleavage yields one m7GDP and
one monophosphate RNA body. XRN1 tracks body equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_aldh2_decap as scaffold, l04_dcp2 as decay
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpcDecapping(Component):
    source = (
        "Assume concerted recruitment at 1 T unit scale, twice the "
        "basal hazard. Borrow 1 T DCP2 turnover and buffer water."
    )
    message: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=capture * message * enzyme * scaffold * activator,
                     per_cycle=[move(1, message, occupied), spend(1, enzyme), spend(1, scaffold), spend(1, activator)])
    cut = cycle(rate=turnover * occupied,
                per_cycle=[move(1, occupied, body), form(1, cap), form(1, enzyme), form(1, scaffold), form(1, activator)],
                publish_extent=True)


nbdy, pair, message, occupied = states = tuple(
    cell.stock(cytosol, key, U) for key in ("available_nbdy", "nbdy_edc4", "epc2_decay_ready", "epc2_nbdy_decapping")
)
parts: tuple[Component, ...] = (
    Access(pool=scaffold.edc4).named("edc4_access"),
    Access(pool=pair).named("nbdy_edc4_access"),
    Access(pool=message).named("epc2_access"),
    # Assume 1 T binding at unit partner and 2 T residence.
    CapPartner(cap=nbdy, partner=scaffold.edc4, occupied=pair, association=1 / (U * T)).named("nbdy_edc4_contact"),
    EpcDecapping(message=message, enzyme=decay.dcp2, scaffold=pair, activator=scaffold.bridge.dcp1a,
                 occupied=occupied, body=decay.epc, cap=decay.cap),
    decay.Decapping(enzyme=decay.dcp2, capped=message, body=decay.epc, cap=decay.cap,
                    activity=0.5 / (U * T)).named("epc2_basal_decapping"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
