"""R-HSA-9944087. Linker access before CHD7 ATP-dependent sliding.

PMID 28533432, purified nucleosome comparison. Treat short linkers
as available to CHD6 and CHD7 and long linkers to all three motors.
Neglect weak short-linker CHD8 capture. Model one footprint per
nucleosome and effective competition, without claiming simultaneous
localization in every cell. CHD6 disruption and CHD8 spacing are not
assigned the CHD7 enhancer-opening sign.

At fixed 1 U combined footprint capacity exchange short and long
fractions. Long-linker occupancy can divert CHD8 from NKD2 and reduce
CHD7-dependent opening at equal available ATP. Keep the existing K4me1
proxy, ATP midpoint and effective cost. Only docked CHD7 is catalytic.
Footprints track motor residence separately from chromatin accessibility.
Include both occupied types in each motor total before free turnover.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_chd6 import chd6
from runs.contributions import l07_chd7 as seven
from runs.contributions.l07_chd8 import chd8
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class LinkerCapture(BAF45Binding):
    source = "Assume equal 1/(U T) capture and 2 T dwell for permissive motor-linker pairs."


short = cell.stock(nucleus, "short_linker_docks", U)
long = cell.stock(nucleus, "long_linker_docks", U)
start: dict[Stock, Quantity] = {short: 0.5 * U, long: 0.5 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=short).named("short_linker_access"),
    RemodelerAccess(pool=long).named("long_linker_access"),
    RemodelerAccess(pool=seven.motor).named("chd7_motor_access"),
)
for label, site, motor in (
    ("short_chd6", short, chd6), ("long_chd6", long, chd6),
    ("short_chd7", short, seven.motor), ("long_chd7", long, seven.motor),
    ("long_chd8", long, chd8),
):
    docked = cell.stock(nucleus, label + "_bound", U)
    start[docked] = 0 * U
    parts += (LinkerCapture(scaffold=site, partner=motor, assembled=docked).named(label + "_bind"),)
    if motor is seven.motor:
        parts += (
            seven.EnhancerSliding(motor=docked, enhancer=seven.me1, closed=ac.closed, opened=ac.opened,
                                  atp=seven.atp_c, adp=seven.adp_c, pi=seven.phosphate_c).named(label + "_slide"),
        )
