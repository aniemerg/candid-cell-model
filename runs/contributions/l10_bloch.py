"""MAR00227 RHEA:46741. Feed both ER routes from a zymosterol pulse.

PMC4501332 isotopic flux in mammalian tissues and cell lines motivates
variable timing of side-chain reduction. Compare desmosterol retention
and cholesterol available to STARD4 with and without active DHCR24.
Either complete route preserves a C27 sterol and consumes two NADPH
and two reduced b5 equivalents. Use existing ER cytosolic-face redox
pools, buffered oxygen, water and protons. Retain original enzyme
turnover without converting hepatocyte DHCR7 hours into model T.
"""
from cellmodel import Component, Quantity, Stock, U, flow, reads_amount
from runs.contributions.l02_sc5d import (
    SterolCompletion, sc5d, dhcr7, reduced, oxidized, cholesterol, nadph, nadp,
)
from runs.contributions.l06_dhcr24 import EarlyReduction, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nsdhl import alcohol, ebp, route
from runs.contributions.l11_ebp import SterolBackflux
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZymosterolShift(Component):
    source = (
        "Q15125 PMID 12133002. Borrow the existing EBP forward coefficient "
        "and measured 14-fold equilibrium bias via SterolBackflux. Assume "
        "dilute occupancy throughout, with no chain selectivity assigned."
    )
    sites: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    shift = flow(source=before, target=after, rate=route.rearrangement * sites * before,
                 publish_total=True)


class BlochReduction(SterolCompletion):
    source = (
        "Q9UBM7 MAR00227. Apply SC5D and DHCR7 dilute laws from the "
        "7-DHC route unchanged to sterols retaining the C24 double bond."
    )


zymosterol, dehydrolathosterol, precursor, desmosterol = (
    cell.stock(cytosol, "er_" + name, U) for name in (
        "zymosterol", "24_dehydrolathosterol", "7_dehydrodesmosterol", "desmosterol",
    )
)
parts: tuple[Component, ...] = (
    ZymosterolShift(sites=ebp, before=zymosterol, after=dehydrolathosterol),
    SterolBackflux(enzyme=ebp, delta7=dehydrolathosterol, delta8=zymosterol).named("bloch_back"),
    BlochReduction(sc5d=sc5d, dhcr7=dhcr7, substrate=dehydrolathosterol, intermediate=precursor,
                   product=desmosterol, reduced=reduced, oxidized=oxidized, donor=nadph, spent=nadp),
    Access(pool=zymosterol).named("zymosterol_access"),
    EarlyReduction(enzyme=active, substrate=zymosterol, product=alcohol,
                   donor=nadph, spent=nadp).named("zymosterol_reduction"),
    EarlyReduction(enzyme=active, substrate=desmosterol, product=cholesterol,
                   donor=nadph, spent=nadp).named("desmosterol_reduction"),
)
start: dict[Stock, Quantity] = {
    zymosterol: 0 * U, dehydrolathosterol: 0 * U, precursor: 0 * U, desmosterol: 0 * U,
}
