"""P51636-2, PMID 15569306. HEK-293 D1 association with caveolin-2
and agonist-dependent cAMP support an optional surface microdomain.
Assume lateral capture of dopamine-bound DRD1, retain dopamine until
exit, and route the captured cohort through Gs. This is an effective
coupling choice. Compare cAMP at fixed surface receptor and Gs with
striatal Golf omitted. One dopamine and one receptor per held site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_adcy5 import occupied
from runs.contributions.l02_fshr import SurfaceEngagement, gs, partner, gtp, gdp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaveolinD1(SurfaceEngagement):
    source = (
        "Borrow reversible surface capture 1/(U T), exit 0.5/T and "
        "ADRB1 Gs exchange 1/(U² T). One available CAV2 site per "
        "recruitment with oligomer size unresolved. Closed site pulse."
    )


sites = cell.stock(cytosol, "surface_cav2_iso2_sites", U)
held = cell.stock(cytosol, "cav2_dopamine_drd1", U)
parts: tuple[Component, ...] = (
    CaveolinD1(receptor=occupied, ligand=sites, occupied=held, trimer=gs.trimer,
               active=gs.active, partners=partner, donor=gtp, released=gdp),
    Access(pool=occupied).named("drd1_dopamine_release_or_cav2"),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}
