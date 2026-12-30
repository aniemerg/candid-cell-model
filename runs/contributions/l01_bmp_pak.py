"""Conditional motile cell pulse. At equal BMP2 vary SOSTDC1 and
compare CDC42 effector demand and cofilin phosphorylation with and
without permissive PIP3. Include GDP and GTP bound to CDC42 in the
guanine balance. One ATP per new LIMK1 mark. Existing SSH1 resets it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_sostdc1 import bound
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_fgd5 import gdp as off, gtp as on
from runs.contributions.l12_rock2 import limk, activated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BmpPakRelay(Component):
    source = (
        "PMIDs 19001503 and 21297993, BMP2-responsive C2C12 cells, "
        "parallel CDC42 and PI3K signals. Assume a distinct unresolved "
        "receptor-coupled CDC42 GEF. Select PAK1 as a group I proxy "
        "for Thr508 transfer, with rapid activation by CDC42-GTP and "
        "permissive PI3K output represented by existing PIP3. Omit "
        "effector sequestration. Borrow l11_fgd5 unit exchange timescale "
        "and l01_camk4 transfer scale. Assume 1 U half-response per signal."
    )
    receptor: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * gef * inactive * donor * receptor / (1 * U + receptor),
                 per_cycle=[move(1, inactive, active), move(1, donor, released)], publish_extent=True)
    _competent = kinase * active / (1 * U + active) * lipid / (1 * U + lipid)
    mark = cycle(rate=activity * _competent * resting * atp,
                 per_cycle=[move(1, resting, marked), move(1, atp, adp)], publish_extent=True)


gef = cell.stock(cytosol, "bmp_coupled_cdc42_gef", U)
pak = cell.stock(cytosol, "competent_pak1", U)
# Newly supplied PAK1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_pak1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as pak1_location
from runs.nuclear_inventory import cell as pak1_inventory
from runs.contributions.l09_turnover import Access as pak1_access
pak1_unloaded = pak1_inventory.stock(pak1_location, "pak1_unloaded", U)
pak1_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    BmpPakRelay(receptor=bound, gef=gef, inactive=off, active=on, donor=gtp, released=gdp,
                kinase=pak, lipid=pip3, resting=limk, marked=activated, atp=atp_c, adp=adp_c),
    synthesis(gef, 0 * U / T, source="Optional BMP-responsive GEF supply."),
    degradation(gef, 0.1 / T, source="Borrow 10 T FGD5 lifetime."),
    synthesis(pak1_unloaded, 0 * U / T, source="Optional PAK1 supply."),
    degradation(pak1_unloaded, pak1_retirement, source="Borrow free PAK3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, pak: 0 * U}
start[pak1_unloaded] = 0 * U
parts = (*parts,
    pak1_access(pool=pak1_unloaded).named("bl_pak1_unloaded_access"),
)
