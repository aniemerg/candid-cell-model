"""Inner root sheath scenario. Compare 2-oleoyl LPA availability
for LPAR6 after matched LIPH and exposed phosphatidate pulses.
Count one TTMP and one LIPH per pair, one palmitate per LPA formed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_liph import active, pa, lpa, bath, OuterLipase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipaseAssociation(SkaPairing):
    source = (
        "Q5BVD1 PMID 32336749 human hair follicle inner root sheath "
        "coexpression and direct C3ORF52-LIPH association. Test one "
        "surface TTMP site per LIPH with 1/(U T) encounter and 2 T "
        "residence. Fixed TTMP pulse, bound LIPH protected from loss."
    )


class AssistedLipase(OuterLipase):
    source = (
        "PMID 32336749 lower TTMP expression accompanied reduced "
        "LIPH-mediated LPA production. Test improved substrate access "
        "by halving effective PA midpoint from 1 to 0.5 U. Mechanism "
        "and magnitude assumed. Keep 1/T turnover, buffered water and "
        "one 16:0 release per 16:0/18:1 PA. Use free LIPH separately."
    )


free = cell.stock(cytosol, "surface_ttmp", U)
held = cell.stock(cytosol, "surface_ttmp_liph", U)
parts: tuple[Component, ...] = (
    LipaseAssociation(first=free, second=active, pair=held),
    Access(pool=active).named("free_liph_access"),
    AssistedLipase(enzyme=held, pa=pa, ligand=lpa, acid=bath, half=0.5 * U),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
