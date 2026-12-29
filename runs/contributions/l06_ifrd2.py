"""Compare PELO recruitment and ABCE1 return of subunits at fixed
vacant couples and varying IFRD2. Count one small and one large subunit
per dormant particle. No stalled message or chain is assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_vacant80s import vacant
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DormantCouple(CapPartner):
    source = (
        "Q12894, PMID 30355441 mammalian reticulocyte structures. "
        "Treat the P/E-site and mRNA-channel occupancy as excluding "
        "PELO recruitment until IFRD2 leaves. Assume one IFRD2 per "
        "vacant couple in this conditional cohort. Borrow only reversible "
        "1:1 kinetics from CapPartner, 2/(U T) capture and 2 T residence. "
        "The cap port represents an 80S, with no message or cap involved."
    )


free = cell.stock(cytosol, "free_ifrd2", U)
held = cell.stock(cytosol, "ifrd2_dormant_80s", U)
binding = DormantCouple(cap=vacant, partner=free, occupied=held)
parts: tuple[Component, ...] = (
    binding, Access(pool=vacant).named("vacant_couple_access"),
    Access(pool=free).named("ifrd2_access"),
    synthesis(free, 0 * U / T, source="Optional reticulocyte-like IFRD2 cohort."),
    degradation(free, 0.05 / T, source="Borrow free PELO lifetime 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
