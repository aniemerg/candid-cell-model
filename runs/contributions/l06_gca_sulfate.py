"""Human-GEM 2.2.0 MAR12236 (CC BY 4.0), Q06520.
Incoming and reconjugated glycocholate share a cytosolic stock.
Compare BSEP export and PAP across PAPS inputs. Keep peroxisomal
GCA separate. Retain one glycine and C24 per bound or sulfated
unit. One PAPS consumed per 3-sulfate and PAP released.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l08_oatp1b1 import gca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycocholateSulfation(BileAcidCapture):
    source = (
        "MAR12236, PMID 19131563. Borrow the parent cholate "
        "0.25/(U T) capture scale without assuming that glycine "
        "conjugation preserves measured affinity. Use common 1/T "
        "release and turnover with PAPS and PAP competition. "
        "Buffer protons and omit sulfate export."
    )


held = cell.stock(cytosol, "sult2a1_gca", U)
sulfate = cell.stock(cytosol, "glycocholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    GlycocholateSulfation(enzyme=active, bile=gca, complexed=held, product=sulfate,
                          donor=paps, spent=pap, capture=0.25 / (U * T)),
    Access(pool=held).named("sult2a1_gca_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, sulfate: 0 * U}
