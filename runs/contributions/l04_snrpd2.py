"""PMID 10025403 resolves the SmD1:D2 dimer. Supply mature,
assembly-ready monomers to the existing U4 five-Sm loading step.
PMID 15848170 places STRAP in active SMN complexes. Represent its
influence through the existing localization of shared SMN only.

Compare matched D1 and U4 input with and without D2 at limiting
versus plentiful cytosolic STRAP. Follow SMN occupancy and nuclear
U4 delivery. Count one D2 per dimer and per loaded or delivered U4.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_u4_sm as u4
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


d1 = cell.stock(cytosol, "assembly_ready_snrpd1", U)
d2 = cell.stock(cytosol, "assembly_ready_snrpd2", U)
parts: tuple[Component, ...] = (
    # Assume 1 T capture at unit partner and 2 T mean residence as in LSM2:3.
    CapPartner(cap=d1, partner=d2, occupied=u4.early, association=1 / (U * T)).named("sm_d1_d2"),
    Access(pool=u4.early).named("sm_d1_d2_access"),
)
start: dict[Stock, Quantity] = {d1: 0 * U, d2: 0 * U}
