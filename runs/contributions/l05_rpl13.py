"""P26373, PMID 23636399 and 32669547 support one eL13 on
human large subunits. Assume nuclear uptake and assign one processed
28S/5.8S set to eL13 before accounting for eL31 and uL15. This
represents occupancy by the late pre-60S stage, without assigning
actual order of binding or a dependence on modification at A4220.

Vary a stable RPL13 template pulse with matched TEX10 processing
and limiting eL31. Follow competition with ZCCHC4 and GTPBP4 entry.
Count one translated chain per completion and retain one per selected
particle. Each occupied set still carries both RNA coding regions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, reads_amount, spend
from runs.contributions import l05_tex10 as rix, l06_gtpbp4 as joint, translation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class El13Loading(Component):
    source = "Borrow uL15 import and capture rates and joint partner encounter scale."
    free: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    enter = flow(source=free, target=nuclear, rate=joint.l06_rpl27a.assembly.transit * free)
    bind = cycle(rate=joint.l06_rpl27a.assembly.incorporation * nuclear * rna,
                 per_cycle=[move(1, rna, loaded), spend(1, nuclear)])
    join = cycle(rate=joint.assembly.association * loaded * el31 * ul15,
                 per_cycle=[move(1, loaded, particle), spend(1, el31), spend(1, ul15)], publish_extent=True)


message, engaged, free = (cell.stock(cytosol, name, U) for name in (
    "rpl13_mrna", "rpl13_ribosomes", "rpl13",
))
nuclear = cell.stock(nucleus, "rpl13", U)
loaded = cell.stock(nucleus, "el13_processed_rna", U)
parts: tuple[Component, ...] = (
    translation.Translation(message=message, free=translation.free, engaged=engaged, product=free).named("translate_rpl13"),
    Access(pool=free).named("rpl13_access"),
    degradation(free, 0.2 / T, source="Match free uL15 loss without converting hepatocyte hours."),
    El13Loading(free=free, nuclear=nuclear, rna=rix.processed, loaded=loaded, el31=joint.l05_rpl31.imported,
                ul15=joint.l06_rpl27a.nuclear, particle=joint.particle),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, free, nuclear, loaded)}
