"""Q07065. Retain CKAP4 at the surface after C100 palmitoylation.

PMIDs 18296695 and 19144824 implicate DHHC2. Follow the later
localization model (doi:10.1038/s41467-023-35921-6, HeLa Fig. 2):
choose exported unmodified CKAP4 reaching a peripheral ZDHHC2
pool, not ER-resident ZDHHC6. Resolve only the post-ER cohort and
approximate greater surface abundance by retention on acylation.
Select one palmitoyl per chain. Bypass ZDHHC5 and deacylation over
this short comparison. No hepatic turnover or active fraction inferred.

Replace preloaded l12_ckap4.free by arriving chains. Compare DKK1
uptake and LRP6 ligand access across ZDHHC2 inputs. Count unretained,
withdrawn, mature, ligand-bound and internal CKAP4 together. The latter
three carry one acyl if supplied exclusively by this route. One free
CoA per transfer, no ligand in the unretained endosomal pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ckap4 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceAcylation(Component):
    source = (
        "Assume only retained chains engage DKK1, a residence-time "
        "limit rather than measured affinity. Assume 1/T maximal "
        "turnover per active DHHC2, unit donor and substrate midpoints "
        "and 2 T unretained residence. Enzyme acyl intermediate implicit."
    )
    enzyme: Stock = reads_amount(U)
    arriving: Stock = reads_amount(U)
    withdrawn: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    loading = turnover * enzyme * donor / (1 * U + donor)
    retain = cycle(rate=loading * arriving / (1 * U + arriving),
                   per_cycle=[move(1, arriving, mature), move(1, donor, carrier)], publish_extent=True)
    withdraw = flow(source=arriving, target=withdrawn, rate=off * arriving)


enzyme, arriving, withdrawn = states = tuple(cell.stock(cytosol, name, U) for name in (
    "peripheral_active_zdhhc2", "unretained_surface_ckap4", "unmodified_endosomal_ckap4",
))
parts: tuple[Component, ...] = (
    SurfaceAcylation(enzyme=enzyme, arriving=arriving, withdrawn=withdrawn,
                     mature=free, donor=acyl_c, carrier=coa),
    Access(pool=arriving).named("ckap4_surface_retention_access"),
    synthesis(enzyme, 0 * U / T, source="Optional mature peripheral ZDHHC2 pulse."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T active writer lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
