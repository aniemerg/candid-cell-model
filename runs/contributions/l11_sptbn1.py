"""Adult cardiac pulse. Compare PERM1 anchoring and calcium exchange
across added spectrin dimers with fixed internal NCX1. Include the
dyadic site in both spectrin and ankyrin totals. Count each NCX1 once
across internal, surface and retired copies.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_perm1 import SarcolemmalContact, ank
from runs.contributions.l01_sptan1 import dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ncx1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DyadRecruitment(SarcolemmalContact):
    source = (
        "Q01082 PMID 25632041 adult cardiac betaII spectrin recruits "
        "ankyrin-B. Exclude the reverse hierarchy in neonatal cells "
        "(PMID 15262991). Interpret mobile alphaII-betaII dimers as "
        "subsarcolemmal here. Assume one ANK2 per recruited dimer, "
        "mutually exclusive dyad and PERM1 locations. Borrow PERM1 "
        "binding and 4 T dwell. Keep scaffold stable over pulse. "
        "Hepatocyte total 49.065/47.395 h (PMID 29449567 row 4575) "
        "does not specify cardiac dimer lifetime or T."
    )


class ExchangerTargeting(Component):
    source = (
        "PMID 25632041 altered NCX localization in mouse heart. "
        "Represent net targeting as delivery of mature exchanger "
        "from a reserve to the functional membrane. Assume reusable "
        "sites, rapid lateral release, unit capture as for spectrin "
        "pairing. Existing NCX1 component owns membrane loss."
    )
    reserve: Stock = reads_amount(U)
    dyad: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    delivery = parameter(1 / (U * T), nonnegative=True)
    target = flow(source=reserve, target=surface, rate=delivery * dyad * reserve, publish_total=True)


dyad = cell.stock(cytosol, "dyadic_sptan1_sptbn1_ank2", U)
reserve = cell.stock(cytosol, "internal_mature_ncx1", U)
parts: tuple[Component, ...] = (
    DyadRecruitment(site=dimer, partner=ank, occupied=dyad),
    Access(pool=ank).named("sarcolemmal_ank2_access"),
    ExchangerTargeting(reserve=reserve, dyad=dyad, surface=active),
)
start: dict[Stock, Quantity] = {dyad: 0 * U, reserve: 0 * U}
