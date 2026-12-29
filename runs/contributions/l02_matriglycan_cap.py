"""R-HSA-9940718. PMC7673472 human HNK-1ST and mouse brain
glycans support 3-O sulfation of terminal GlcA blocking extension.
Select a neural DAG1 pulse ending in GlcA at the existing ready
stage. Compare capping now versus one further LARGE Xyl/GlcA repeat.
Resolve both sugar transfers after the prepaid initial donor allotment.
Use shared B4GAT1:LARGE capacity as a proxy for active LARGE and
the l02_b4galt2 rapid UDP-GlcA delivery approximation.

Each cap releases PAP, each completed repeat two UDP. Both retain
one DAG1 pair. Hold the longer and capped cohorts distinct on delivery
without assuming different binding affinities. Compare PAPS available
to NCAM1 and UDP-Xyl to linker initiation. Supply CHST10 explicitly.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_chst10 import HNK1ST, active
from runs.contributions.l02_gal3st1 import paps, pap
from runs.contributions.l03_dystroglycan import golgi_stock, extension, ready, xylose, udp
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LargeAddition(CoreM3Step):
    source = (
        "PMC7673472. Assume 1/(U² T) per LARGE activity at low load, "
        "as in ER M3 addition. Reuse l02_sspn allocation of ready pairs."
    )


capped = golgi_stock("dag1_matriglycan_glca3s")
xyl = golgi_stock("dag1_extra_xyl")
longer = golgi_stock("dag1_extra_xyl_glca")
short_out = cell.stock(cytosol, "surface_dag1_glca3s", U)
long_out = cell.stock(cytosol, "surface_dag1_extra_repeat", U)
parts: tuple[Component, ...] = (
    HNK1ST(active=active, donor=paps, spent=pap, acceptor=ready,
           product=capped).named("matriglycan_cap"),
    LargeAddition(active=extension, site=ready, donor=xylose, product=xyl,
                  released=udp).named("large_extra_xylose"),
    LargeAddition(active=extension, site=xyl, donor=uronate, product=longer,
                  released=udp).named("large_extra_glca"),
    SurfaceDelivery(arrived=capped, exposed=short_out).named("dag1_capped_delivery"),
    SurfaceDelivery(arrived=longer, exposed=long_out).named("dag1_longer_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (capped, xyl, longer, short_out, long_out)}
