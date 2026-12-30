"""Cytosolic SULT2A1 captures glycoursodeoxycholate and tauroursodeoxycholate.

Adapted from Human-GEM 2.2.0 (CC BY 4.0), Q06520, PMIDs 16949895,
19131563 and 25210150. Free and occupied forms retain one enzyme site
each. One PAPS yields one PAP and one bile 3-sulfate. Capture reduces
the substrate available for export or reconjugation. Sulfate export
is unresolved. The common free sites have one supply and loss owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l08_oatp1b1 import gudca
from runs.contributions.l08_oatp1b1 import tudca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConjugateCapture(BileAcidCapture):
    source = (
        "MAR12245 and MAR12299. Assume encounter coefficients in "
        "1/(U T) on the l06_cdca and l06_gca_sulfate scales. "
        "Release 1/T and transfer 1/T with a 1 U PAPS midpoint and "
        "PAP competition are estimates. Protons are buffered."
    )


# MAR12245
held_gudca = cell.stock(cytosol, "sult2a1_gudca", U)
sulfate_gudca = cell.stock(cytosol, "glycoursodeoxycholate_3_sulfate", U)
# MAR12299
held_tudca = cell.stock(cytosol, "sult2a1_tudca", U)
sulfate_tudca = cell.stock(cytosol, "tauroursodeoxycholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    ConjugateCapture(
        enzyme=active, bile=gudca, complexed=held_gudca, product=sulfate_gudca,
        donor=paps, spent=pap, capture=0.5 / (U * T), escape=1 / T,
    ).named("met_sult2a1_gudca"),
    Access(pool=held_gudca, ceiling=4 / T).named("met_held_sult2a1_gudca_access"),
    ConjugateCapture(
        enzyme=active, bile=tudca, complexed=held_tudca, product=sulfate_tudca,
        donor=paps, spent=pap, capture=1 / (U * T), escape=1 / T,
    ).named("met_sult2a1_tudca"),
    Access(pool=held_tudca, ceiling=4 / T).named("met_held_sult2a1_tudca_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (held_gudca, sulfate_gudca, held_tudca, sulfate_tudca)
}
