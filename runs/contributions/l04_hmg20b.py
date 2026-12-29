"""PMC3361438 supports BRAF35 SUMO-dependent retention of
LSD1-CoREST at neuronal genes. Transfer direction to human neural
progenitors. Supply a competent premarked HMG20B fraction only.
Resolve additional sustained target residence, leaving basal complex
formation independent of SUMO. One effective RE1 footprint with
compatible chromatin per retained unit. No inferred SUMO copy count,
new conjugation, local mark identity or direct gene output.

At equal REST input vary competent HMG20B for REST-bound CoREST
residence, competing HES1 repression and K4 oxidation. Count one
REST and CoREST set per retained footprint, including KDM1A and
FAD. One intact HMG20B unit returns with its pre-existing marks.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_znf335_rest as rest, l07_lsd1 as lsd
from runs.contributions.l07_ptov1 import RepressiveCapture
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BrafRetention(RepressiveCapture):
    source = "Assume concerted retention 1/(U² T) and 2 T dwell as for PTOV1. No assembly order."


marked, sites, held = states = tuple(cell.stock(nucleus, k, U) for k in (
    "sumoylated_hmg20b", "hmg20b_sensitive_re1", "re1_hmg20b_rest_corest",
))
parts: tuple[Component, ...] = (
    Access(pool=rest.held).named("rest_corest_access"),
    BrafRetention(factor=marked, partner=rest.held, available=sites, occupied=held),
    # Preserve K4 turnover while recruited. Oxygen and water buffered as in l07_lsd1.
    lsd.K4Oxidation(active=held, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
                    carbon=lsd.released, oxidant=lsd.peroxide).named("hmg20b_k4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
