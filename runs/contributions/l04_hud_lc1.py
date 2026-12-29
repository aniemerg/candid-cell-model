"""PMID 21288476. Neuronal HuD binds MAP1B light chain and RNA
simultaneously in vitro. Model the microtubule-associated fraction
as a cytosolic state with abundant lattice. Assume GAP43 cargo
and rapid processing of translated MAP1B with LC1 still associated.
Partition MAP1B away from soluble EB capture by localization, without
requiring overlapping contact sites. Release intact mRNP before HuD
exchange. Keep initiation rates unchanged in the tethered state.

Compare MAP1B translation at matched neuronal HuD and GAP43 pulses
for soluble EB3 and protected GAP43. Include both tethered states
in MAP1B, HuD and corresponding template totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_elavl4 as hud
from runs.contributions.l05_cap import CapPartner, product
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, cargo, coefficient in (("plain", hud.plain, 0.5), ("nm", hud.marked, 1)):
    tethered = cell.stock(cytosol, "lc1_hud_gap43_" + label, U)
    parts += (
        Access(pool=cargo).named("hud_gap43_access_" + label),
        # Borrow 1/(U T) docking and 2 T residence from MAP1B:EB.
        CapPartner(cap=product, partner=cargo, occupied=tethered,
                   association=1 / (U * T)).named("lc1_hud_" + label),
        hud.target.PlainInitiation(message=tethered, free=hud.target.tr.free, engaged=hud.target.engaged,
                                   loading=coefficient / (U * T)).named("lc1_gap43_load_" + label),
    )
    start[tethered] = 0 * U
