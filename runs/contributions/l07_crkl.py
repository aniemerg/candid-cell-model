"""Route a reelin-associated CRKL cohort to the existing Rap1A cycle.

P46109 PMID 15062102 reports phospho-Dab1 binding to CrkL, C3G
association, C3G phosphorylation and Rap1 activation in neuronal
models. Select the Rap1A fraction and assume local SFK access for
one effective C3G mark. The kinase assignment and ordered contacts
are hypotheses. Use one shared adaptor site on the receptor-bound
DAB1. Human liver CRKL totals cannot set neuronal availability.

At equal engaged receptor sites and C3G, vary CRKL. Compare SOCS7
capture, free C3G for CRK and KRIT1 access to GTP-Rap1A. Retain
one receptor, phospho-DAB1 and CRKL from docking through exchange.
Count one additional phosphate on activated and nucleotide-free
complexes. Release C3G after effective reset with phosphate recovery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_dab1 as d, l11_rapgef1 as r
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CrklContact(BAF45Binding):
    source = "Borrow DAB1-CRK contact at 1/(U T) and 2 T residence for each step."


class LocalC3g(Component):
    source = (
        "Borrow DAB1 unit SFK transfer 1/(U² T) and endosomal C3G "
        "1/(U T) nucleotide exchange. Assume effective 2 T active "
        "dwell before dephosphorylation, with phosphatase buffered."
    )
    poised: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=k * kinase * poised * atp,
                     per_cycle=[move(1, poised, competent), move(1, atp, adp)])
    strip = cycle(rate=reset * competent, per_cycle=[move(1, competent, poised), form(1, pi)])
    unload = cycle(rate=exchange * competent * resting,
                   per_cycle=[move(1, resting, empty), spend(1, competent), form(1, gdp)])
    reload = cycle(rate=exchange * empty * gtp,
                   per_cycle=[move(1, empty, loaded), spend(1, gtp), form(1, competent)], publish_extent=True)


crkl, docked, poised, competent, empty = states = tuple(cell.stock(cytosol, key, U) for key in (
    "available_crkl", "dab1_crkl", "dab1_crkl_c3g", "dab1_crkl_c3g_p", "dab1_crkl_c3g_p_rap1a",
))
parts: tuple[Component, ...] = (
    CrklContact(scaffold=d.phospho, partner=crkl, assembled=docked).named("dab1_add_crkl"),
    CrklContact(scaffold=docked, partner=r.enzyme, assembled=poised).named("dab1_add_c3g"),
    LocalC3g(poised=poised, competent=competent, empty=empty, kinase=d.kinase, atp=d.atp_c,
             adp=d.adp_c, pi=phosphate_c, resting=r.idle, loaded=r.active, gdp=r.gdp, gtp=r.gtp),
    *(Access(pool=s).named(f"crkl_access_{i}") for i, s in enumerate((docked, poised, competent))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
