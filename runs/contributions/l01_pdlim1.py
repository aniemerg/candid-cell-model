"""PMIDs 10753915 and 19366376. CLP36 associates with ACTN4
and forms a complex with palladin and alpha-actinin. Test a mobile
epithelial ACTN4 fraction available to both palladin and NHERF2.
Compare NHE3 internalization with varying PDLIM1 and constant calcium.
One actinin dimer remains in every ternary unit and apical cluster.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nherf2 import linker
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalladinContact(SkaPairing):
    source = (
        "Assume PDLIM1 first binds one cortical palladin site and then "
        "retains one nearby actinin dimer outside the exchangeable apical "
        "pool. Use 1 T encounters at unit inputs and 2 T residence as "
        "for other cortical scaffolds. No shared epitope inferred."
    )


free, site, docked, joint = (
    cell.stock(cytosol, name, U) for name in (
        "free_pdlim1", "cortical_palladin_sites", "palladin_pdlim1", "palladin_pdlim1_actn4",
    )
)
parts: tuple[Component, ...] = (
    PalladinContact(first=free, second=site, pair=docked).named("pdlim1_palladin"),
    PalladinContact(first=docked, second=linker, pair=joint).named("pdlim1_actn4"),
    Access(pool=docked).named("palladin_pdlim1_access"),
    Access(pool=linker).named("apical_actn4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, site, docked, joint)}
