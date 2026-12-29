"""PMID 29695716. PRP4K promotes nuclear exclusion of YAP via
non-S127 sites. PMC11072208 summarizes XPO1 involvement in YAP
export. Follow a responsive fraction of ZO-2-delivered YAP2, pooling
release from ZO-2, its rapid return to junctions and one effective
serine transfer. No YAP tyrosine mark carried on this input. Retain
the nuclear splicing kinase. Borrow XPO1 loading and RanBP2 stripping
from Chibby, leaving Ran hydrolysis and XPO1 return to that route.

PMID 33630828 supports PPM1A activity on YAP. Assume accessibility
of the effective mark to a supplemental cytosolic fraction. The exact
site and timing of this reset are uncertain. Buffer metals and water.
Compare matched imported YAP with and without active PRP4K for XPO1
availability and mobile YAP returned to PDLIM7. One phosphate per
marked, arriving or exported cargo. One XPO1 and Ran per arriving unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_tjp2 as cargo, l04_u46 as splice, l08_cby1 as pore
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class YapRedistribution(Component):
    source = "Assume 1 T unit marking and 1 T unit dephosphorylation. No physical ATP calibration."
    kinase: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * imported * atp,
                 per_cycle=[move(1, imported, marked), form(1, scaffold), move(1, atp, adp)])
    transit = cycle(rate=pore.route.transit * carrier * ran * marked,
                    per_cycle=[move(1, marked, arrived), spend(1, carrier), spend(1, ran)])
    strip = cycle(rate=pore.route.stripping * ranbp2 * arrived,
                  per_cycle=[move(1, arrived, exported), form(1, stripped)], publish_extent=True)
    reset = cycle(rate=hydrolysis * enzyme * exported,
                  per_cycle=[move(1, exported, mobile), form(1, phosphate)], publish_extent=True)


marked = cell.stock(nucleus, "prp4k_marked_yap2", U)
arrived, exported, enzyme = (cell.stock(cytosol, key, U) for key in
                              ("xpo1_ran_prp4k_yap2", "exported_prp4k_yap2", "cytosolic_ppm1a"))
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic PPM1A supply."),
    degradation(enzyme, 0.1 / T, source="Borrow nuclear PPM1A lifetime of 10 T."),
    YapRedistribution(kinase=splice.kinase, imported=cargo.inside, scaffold=cargo.mobile,
                      atp=splice.atp_c, adp=splice.adp_c, marked=marked, carrier=pore.xpo1,
                      ran=pore.ran_gtp, arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                      exported=exported, enzyme=enzyme, mobile=cargo.yap, phosphate=splice.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, arrived, exported, enzyme)}
