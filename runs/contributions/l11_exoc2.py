"""Sec5 enters the shared octamer and regulates RalA release.

With matched remaining subunits vary Sec5 and follow exocyst supply.
During insulin-dependent motor delivery compare RalA recycling and
GLUT4 fusion at fixed TBK1 with or without cortical PKC. Include one
Sec5 per exocyst and one GLUT4, octamer and phosphate in marked.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_exoc3 import SecSixContact, other
from runs.contributions.l01_fscn1 import kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_myo1c import locked, active, held, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecFiveContact(SecSixContact):
    source = (
        "Q96KP1 PMC5971111 Fig 4 yeast Sec3-Sec5 CorEx pair. Borrow "
        "1:1 pairing and existing Sec6-Sec8 rates for human EXOC1/2."
    )


class SecFiveReset(Component):
    source = (
        "PMID 21516108 adipocyte GLUT4 trafficking and Sec5 Ser89 "
        "phosphorylation. Assume RalA rapidly samples Exo84 and Sec5 "
        "within the shared locked population. Allow an alternative PKC "
        "release at Sec5 using cortical PRKCA and the TBK1 unit ATP "
        "rate. Assume associated phosphatase remains scaffold-bound, "
        "resetting one mark over 2 T before normal fusion. No second "
        "RalA or exocyst capture."
    )
    pkc: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    unlock = cycle(rate=marking * pkc * engaged * atp,
                   per_cycle=[move(1, engaged, modified), form(1, released), move(1, atp, adp)],
                   publish_extent=True)
    reset = cycle(rate=removal * modified, per_cycle=[move(1, modified, ready), form(1, pi)])


one, two, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_exoc1", "free_exoc2", "glut4_exocyst_sec5_ps89"))
parts: tuple[Component, ...] = (
    SecFiveContact(first=one, second=two, pair=other),
    Access(pool=other).named("sec3_sec5_access"),
    SecFiveReset(pkc=kinase, engaged=locked, modified=marked, released=active,
                 ready=held, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
