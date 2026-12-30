"""Share PAK3 between RAC1 and CDC42 without consuming GTP twice.

Compare CDC42-driven Arp recruitment under a fixed CDC42 pulse with
and without competing RAC1-GTP from Kalirin. Count one bound guanine
nucleotide in either complex until release. Each completed activation
converts one ATP to ADP and leaves a marked PAK3, with reset outside
this interval. Bound GTPases are unavailable to their free-state GAPs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_armus import rac
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PakEngagement(Component):
    source = (
        "O75914, R-HSA-8981926. PMID 7559398 reports murine PAK3 "
        "binding and stimulated autophosphorylation with active CDC42 "
        "or Rac. Assume equal 1 T capture and activation at unit inputs, "
        "one representative phosphate per active site and competing "
        "escape after 2 T. No trans-substrate assignment. Buffer protons."
    )
    kinase: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=ceiling * occupied, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * kinase * switch,
                 per_cycle=[spend(1, switch), move(1, kinase, occupied)])
    detach = cycle(rate=escape * occupied,
                   per_cycle=[form(1, switch), move(1, occupied, kinase)])
    activate = cycle(rate=activity * occupied * atp,
                     per_cycle=[move(1, occupied, active), form(1, switch), move(1, atp, adp)],
                     publish_extent=True)


class PakAccess(Component):
    source = "Allow two unit engagements per T. l11_fgd5 handles CDC42."
    free: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    kinases = share(free, capacity=ceiling * free, grant=proportional)
    switches = share(rac, capacity=ceiling * rac, grant=proportional)


free = cell.stock(cytosol, "available_pak3", U)
active = cell.stock(cytosol, "autophosphorylated_pak3", U)
routes = tuple(
    PakEngagement(kinase=free, switch=switch, occupied=cell.stock(cytosol, name + "_gtp_pak3", U),
                  active=active, atp=atp_c, adp=adp_c).named(name + "_pak3")
    for name, switch in (("rac1", rac), ("cdc42", gtp))
)
# Newly supplied PAK3 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_pak3
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as pak3_location
from runs.nuclear_inventory import cell as pak3_inventory
from runs.contributions.l09_turnover import Access as pak3_access
pak3_unloaded = pak3_inventory.stock(pak3_location, "pak3_unloaded", U)
pak3_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    *routes, PakAccess(free=free, rac=rac),
    synthesis(pak3_unloaded, 0 * U / T, source="Optional neuronal PAK3 pulse."),
    degradation(pak3_unloaded, pak3_retirement, source="Borrow Kalirin residence for free kinase."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U, **{route.occupied: 0 * U for route in routes}}
start[pak3_unloaded] = 0 * U
parts = (*parts,
    pak3_access(pool=pak3_unloaded).named("bl_pak3_unloaded_access"),
)
