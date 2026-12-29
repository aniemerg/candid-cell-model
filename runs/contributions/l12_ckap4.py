"""Q07065. PMID 27322059 reports comparable DKK1 affinity for
CKAP4 and LRP6 via distinct domains and clathrin-dependent uptake
of CKAP4. Resolve a surface-accessible epithelial receptor cohort,
separate from ER anchorage. Assume spatially distinct receptor
neighborhoods, without claiming mutually exclusive ligand epitopes.
Total hepatocyte copies and 116-124 h lifetimes (PMIDs 35579278,
29449567) do not set surface fraction or model T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceCapture(Component):
    source = (
        "Match LRP6 effective binding at 1/(U T) and 2 T dwell "
        "per receptor equivalent. Use the same pit availability "
        "proxy at 1/(U T) without requiring Kremen or assigning "
        "a specific adaptor. Assume cointernalization and retention "
        "through the short uptake window."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * receptor * ligand,
                 per_cycle=[move(1, receptor, bound), spend(1, ligand)])
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, receptor), form(1, ligand)])
    enter = flow(source=bound, target=internal, rate=uptake * bound * pits, publish_total=True)


free, bound, internal = (cell.stock(cytosol, label, U) for label in (
    "surface_ckap4", "surface_ckap4_dkk1", "internal_ckap4_dkk1",
))
parts: tuple[Component, ...] = (
    SurfaceCapture(receptor=free, ligand=ligand, bound=bound, pits=pit, internal=internal),
    Access(pool=ligand).named("external_dkk1_access"),
    Access(pool=bound).named("ckap4_dkk1_access"),
)
# Compare LRP6 accessibility at fixed l07_dkk1 output across CKAP4
# inputs. Include bound and internal in both receptor and ligand totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, internal)}
