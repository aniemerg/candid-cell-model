"""Human-GEM 2.2.0 MAR12173 (CC BY 4.0), Q06520.
Compare free cholate for SLC27A5 and PAP input to BPNT1 after
OATP delivery. Count one sterol and SULT2A1 per held complex,
one PAPS converted to PAP per 3-sulfate. Retain product locally.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l08_oatp1b1 import cholate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CholateSulfation(BileAcidCapture):
    source = (
        "PMID 20102295 recombinant human SULT2A1 gives cholic "
        "acid the lowest apparent affinity among tested bile acids. "
        "Assume fourfold slower capture than CDCA, retaining 1/T "
        "release and processing, 1 U PAPS and PAP scales. The "
        "ranking alone motivates the change. Protons buffered."
    )


held = cell.stock(cytosol, "sult2a1_cholate", U)
sulfate = cell.stock(cytosol, "cholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    CholateSulfation(enzyme=active, bile=cholate, complexed=held, product=sulfate,
                     donor=paps, spent=pap, capture=0.25 / (U * T)),
    Access(pool=held).named("sult2a1_cholate_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, sulfate: 0 * U}
