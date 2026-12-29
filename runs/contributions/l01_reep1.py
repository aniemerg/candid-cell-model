"""Bridge the ER-facing atlastin pool to existing microtubules.

Q9H902, PMID 20200447 supports REEP1 association with atlastin-1
and microtubules. Hypothesize simultaneous occupancy by one
ER-localized REEP1 opportunity, one ATL1 capacity pair and one
polymer footprint. The contact leaves both ATL1 catalytic sites
competent. Assume protection from pair retirement while attached.

Vary inserted REEP1 at fixed polymer and contact input. Compare
polymer turnover and aggregate ATL1 fusion across free and tethered
pairs. Both routes draw on the same ER contacts. Each tether holds
one REEP1 and lattice dimer. The ternary also retains two ATL1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l08_atl1 import AtlastinFusion, pairs, contacts, fused, gtp, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubularContact(TransContact):
    source = (
        "Assume ordered track then pair recruitment on the cytosolic "
        "ER face with 1/(U T) association and 2 T residence."
    )


free, anchored, held = (cell.stock(cytosol, label, U) for label in (
    "er_inserted_reep1", "reep1_microtubule", "reep1_microtubule_atl1_pair",
))
parts: tuple[Component, ...] = (
    Access(pool=pairs).named("atl1_pair_access"),
    Access(pool=anchored).named("reep1_track_access"),
    TubularContact(receptor=free, sites=polymer, occupied=anchored).named("reep1_track"),
    TubularContact(receptor=anchored, sites=pairs, occupied=held).named("reep1_atl1"),
    AtlastinFusion(pairs=held, open_contacts=contacts, fused=fused,
                   donor=gtp, spent=gdp, phosphate=phosphate_c).named("reep1_atl1_fusion"),
)
start: dict[Stock, Quantity] = {free: 0 * U, anchored: 0 * U, held: 0 * U}
