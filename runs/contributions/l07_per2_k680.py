"""K680 removal feeds a CRY-compatible PER2 fraction into clock feedback.

R-HSA-9958983 and PMID 32369735 Fig 5G. The acetyl mimic associated
less with CRY1 in nuclear extracts. Assume an optional acetylated input
has negligible effective association until deacetylated. Return it to
the rapid nucleocytosolic PER family pool whose effect requires CRY.
Kinase-containing heteromers and phosphorylation remain unresolved.
Do not equate phosphorylation near the transport domain with creation
of the distinct phosphodegron in l09_per2.

Move 0.01 U from the bulk PER pulse into acetylated precursor. Compare
limiting and supplied NAD at fixed CRY. Follow PER return, NAMPT RNA and
the subsequent NAD supply. Each return spends one NAD and releases a
nicotinamide and acetyl-ADP-ribose. Allow slower loss of the protected
precursor. The bulk pool retains its own 4 T lifetime after conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l07_sirt1 as s
from runs.contributions.l07_clock import per
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Per2Removal(s.H4K16Turnover):
    source = (
        "PMID 32369735. Borrow SIRT1 H4K16 0.5/(U² T) rate with rapid "
        "nuclear exchange of released PER2, buffered water and protons."
    )


acetylated = cell.stock(nucleus, "per2_ac_k680", U)
start: dict[Stock, Quantity] = {acetylated: 0 * U}
parts: tuple[Component, ...] = (
    Per2Removal(enzyme=s.sirt1, modified=acetylated, available=per, cofactor=s.nad,
                released=s.nicotinamide, acetyl_product=s.acetyl_adpr),
    RemodelerAccess(pool=acetylated).named("per2_k680_access"),
    pt.degradation(acetylated, 0.125 / T, source="Assume double bulk lifetime for protected input."),
)
