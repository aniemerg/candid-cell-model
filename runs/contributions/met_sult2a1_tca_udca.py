"""Cytosolic SULT2A1 captures taurocholate and ursodeoxycholate.

Adapted from Human-GEM 2.2.0 (CC BY 4.0), Q06520, PMIDs 16949895,
19131563 and 25210150. Free and occupied forms retain one enzyme site
each. One PAPS yields one PAP and one bile 3-sulfate. Capture reduces
the substrate available for export or reconjugation. Sulfate export
is unresolved. The common free sites have one supply and loss owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l08_oatp1b1 import tca
from runs.contributions.l05_gudca import udca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConjugateCapture(BileAcidCapture):
    source = (
        "MAR12286 and MAR12305. Assume encounter coefficients in "
        "1/(U T) on the l06_cdca and l06_gca_sulfate scales. "
        "Release 1/T and transfer 1/T with a 1 U PAPS midpoint and "
        "PAP competition are estimates. Protons are buffered."
    )


# MAR12286
held_tca = cell.stock(cytosol, "sult2a1_tca", U)
sulfate_tca = cell.stock(cytosol, "taurocholate_3_sulfate", U)
# MAR12305
held_udca = cell.stock(cytosol, "sult2a1_udca", U)
sulfate_udca = cell.stock(cytosol, "ursodeoxycholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    ConjugateCapture(
        enzyme=active, bile=tca, complexed=held_tca, product=sulfate_tca,
        donor=paps, spent=pap, capture=1 / (U * T), escape=1 / T,
    ).named("met_sult2a1_tca"),
    Access(pool=held_tca, ceiling=4 / T).named("met_held_sult2a1_tca_access"),
    ConjugateCapture(
        enzyme=active, bile=udca, complexed=held_udca, product=sulfate_udca,
        donor=paps, spent=pap, capture=0.5 / (U * T), escape=1 / T,
    ).named("met_sult2a1_udca"),
    Access(pool=held_udca, ceiling=4 / T).named("met_held_sult2a1_udca_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (held_tca, sulfate_tca, held_udca, sulfate_udca)
}
