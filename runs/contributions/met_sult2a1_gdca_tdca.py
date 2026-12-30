"""Cytosolic SULT2A1 captures glycodeoxycholate and taurodeoxycholate.

Adapted from Human-GEM 2.2.0 (CC BY 4.0), Q06520, PMIDs 16949895,
19131563 and 25210150. Free and occupied forms retain one enzyme site
each. One PAPS yields one PAP and one bile 3-sulfate. Capture reduces
the substrate available for export or reconjugation. Sulfate export
is unresolved. The common free sites have one supply and loss owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l06_dca_ligase import gdca
from runs.contributions.l08_oatp1b1 import tdca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConjugateCapture(BileAcidCapture):
    source = (
        "MAR12242 and MAR12293. Assume encounter coefficients in "
        "1/(U T) on the l06_cdca and l06_gca_sulfate scales. "
        "Release 2/T and transfer 1/T with a 1 U PAPS midpoint and "
        "PAP competition are estimates. Protons are buffered."
    )


# MAR12242
held_gdca = cell.stock(cytosol, "sult2a1_gdca", U)
sulfate_gdca = cell.stock(cytosol, "glycodeoxycholate_3_sulfate", U)
# MAR12293
held_tdca = cell.stock(cytosol, "sult2a1_tdca", U)
sulfate_tdca = cell.stock(cytosol, "taurodeoxycholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    ConjugateCapture(
        enzyme=active, bile=gdca, complexed=held_gdca, product=sulfate_gdca,
        donor=paps, spent=pap, capture=0.25 / (U * T), escape=2 / T,
    ).named("met_sult2a1_gdca"),
    Access(pool=held_gdca, ceiling=4 / T).named("met_held_sult2a1_gdca_access"),
    ConjugateCapture(
        enzyme=active, bile=tdca, complexed=held_tdca, product=sulfate_tdca,
        donor=paps, spent=pap, capture=0.5 / (U * T), escape=2 / T,
    ).named("met_sult2a1_tdca"),
    Access(pool=held_tdca, ceiling=4 / T).named("met_held_sult2a1_tdca_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (held_gdca, sulfate_gdca, held_tdca, sulfate_tdca)
}
