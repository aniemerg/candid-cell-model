"""Compare mTORC1 recovery with and without active AKT at fixed PRAS40.
Count docked forms in surface mTORC1 and each product in total PRAS40.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma
from runs.contributions.l06_akt1s1 import active, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pras40Release(Component):
    source = (
        "Q96B36, PMID 12524439 and 18372248. AKT marks T246, mTORC1 "
        "marks S221. Assume that order on occupied complexes and fast "
        "dissociation after both modifications. Omit other sites and "
        "reset during this pulse. Assume 1 T per transfer at unit inputs."
    )
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=initiation * kinase * docked * atp,
                  per_cycle=[move(1, docked, primed), move(1, atp, adp)], publish_extent=True)
    release = cycle(rate=completion * primed * atp,
                    per_cycle=[spend(1, primed), form(1, surface), form(1, released),
                               move(1, atp, adp)], publish_extent=True)


class Pras40Capture(AdapterBinding):
    source = (
        "PMID 18372248. Represent 14-3-3 by one shared YWHAG dimer "
        "per double-marked chain, no isoform preference inferred. "
        "Borrow MITF 1/(U T) capture and 0.5/T release."
    )


primed, released, held = (cell.stock(cytosol, name, U) for name in (
    "pras40_t246_surface_mtorc1", "pras40_t246_s221", "pras40_t246_s221_ywhag",
))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("docked_pras40_access"),
    Pras40Release(kinase=akt, docked=bound, primed=primed, released=released,
                  surface=active, atp=atp_c, adp=adp_c),
    Pras40Capture(factor=released, vacant=gamma, bound=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primed, released, held)}
