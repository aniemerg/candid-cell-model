"""Compete with MLK3 and MEKK3 for MKK7 in a JNK1-like cohort.
Follow JNK priming by the existing MKK7 owner after complex resolution.
Include two- and three-member assemblies in MEKK2 and MKK7 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mlk3 import resting, active, unmarked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mekk2Relay(Component):
    source = (
        "Q9Y2U5, PMC85399 interaction and activation assays support "
        "MEKK2:JNKK2:JNK1. Assume one of each, MKK7 docking first, "
        "1 T unit-input encounters, 2 T residence before escape. Select "
        "complex-assisted branch only. Borrow MLK3 two ATP per MKK7 "
        "and 2 T completion at unit ATP. Assume rapid release before "
        "JNK marking, retaining both phosphates on MKK7."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    jnk: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U*T), nonnegative=True)
    dock = cycle(rate=bind * kinase * substrate, per_cycle=[move(1, kinase, pair), spend(1, substrate)])
    detach = cycle(rate=off * pair, per_cycle=[move(1, pair, kinase), form(1, substrate)])
    recruit = cycle(rate=bind * pair * jnk, per_cycle=[move(1, pair, triple), spend(1, jnk)])
    release = cycle(rate=off * triple, per_cycle=[move(1, triple, pair), form(1, jnk)])
    complete = cycle(rate=activity * triple * atp,
                     per_cycle=[move(1, triple, kinase), form(1, activated), form(1, jnk), move(2, atp, adp)],
                     publish_extent=True)


kinase, pair, triple = (cell.stock(cytosol, name, U) for name in
                        ("active_map3k2", "mekk2_mkk7", "mekk2_mkk7_jnk"))
# Newly supplied MAP3K2 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_map3k2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as map3k2_location
from runs.nuclear_inventory import cell as map3k2_inventory
from runs.contributions.l09_turnover import Access as map3k2_access
map3k2_unloaded = map3k2_inventory.stock(map3k2_location, "map3k2_unloaded", U)
map3k2_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    synthesis(map3k2_unloaded, 0 * U/T, source="Conditional activated MEKK2 arrival."),
    degradation(map3k2_unloaded, map3k2_retirement, source="Assume free lifetime 10 T as for MLK3."),
    Access(pool=kinase).named("mekk2_access"),
    Access(pool=pair).named("mekk2_mkk7_access"),
    Access(pool=triple).named("mekk2_mkk7_jnk_access"),
    Access(pool=unmarked).named("unmarked_jnk_access"),
    Mekk2Relay(kinase=kinase, substrate=resting, jnk=unmarked, pair=pair, triple=triple,
               activated=active, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, pair, triple)}
start[map3k2_unloaded] = 0 * U
parts = (*parts,
    map3k2_access(pool=map3k2_unloaded).named("bl_map3k2_unloaded_access"),
)
