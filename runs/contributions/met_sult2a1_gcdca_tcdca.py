"""Cytosolic SULT2A1 captures glycochenodeoxycholate and taurochenodeoxycholate.

Adapted from Human-GEM 2.2.0 (CC BY 4.0), Q06520, PMIDs 16949895,
19131563 and 25210150. Free and occupied forms retain one enzyme site
each. One PAPS yields one PAP and one bile 3-sulfate. Capture reduces
the substrate available for export or reconjugation. Sulfate export
is unresolved. The common free sites have one supply and loss owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l08_oatp1b1 import gcdca
from runs.contributions.l08_oatp1b1 import tcdca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConjugateCapture(BileAcidCapture):
    source = (
        "MAR12239 and MAR12290. Assume encounter coefficients in "
        "1/(U T) on the l06_cdca and l06_gca_sulfate scales. "
        "Release 1/T and transfer 1/T with a 1 U PAPS midpoint and "
        "PAP competition are estimates. Protons are buffered."
    )


# MAR12239
held_gcdca = cell.stock(cytosol, "sult2a1_gcdca", U)
sulfate_gcdca = cell.stock(cytosol, "glycochenodeoxycholate_3_sulfate", U)
# MAR12290
held_tcdca = cell.stock(cytosol, "sult2a1_tcdca", U)
sulfate_tcdca = cell.stock(cytosol, "taurochenodeoxycholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    ConjugateCapture(
        enzyme=active, bile=gcdca, complexed=held_gcdca, product=sulfate_gcdca,
        donor=paps, spent=pap, capture=1 / (U * T), escape=1 / T,
    ).named("met_sult2a1_gcdca"),
    Access(pool=held_gcdca, ceiling=4 / T).named("met_held_sult2a1_gcdca_access"),
    ConjugateCapture(
        enzyme=active, bile=tcdca, complexed=held_tcdca, product=sulfate_tcdca,
        donor=paps, spent=pap, capture=0.5 / (U * T), escape=1 / T,
    ).named("met_sult2a1_tcdca"),
    Access(pool=held_tcdca, ceiling=4 / T).named("met_held_sult2a1_tcdca_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (held_gcdca, sulfate_gcdca, held_tcdca, sulfate_tcdca)
}
