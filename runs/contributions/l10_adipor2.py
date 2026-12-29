"""Q86V24. Compare CaMKK2 input and SPHK1 substrate at fixed
extracellular adiponectin as the ADIPOR2 fraction rises. Use one
assembly per occupied receptor as in l03_adipor1. Each accessible
d18:1/18:0 ceramide yields one sphingosine and one stearate.
No direct ligand-driven PPARA activation assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_adipor1 import ligand
from runs.contributions.l05_stearate import acid
from runs.contributions.l09_sphingosine import lipid
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdipoTwoBinding(EffectorBinding):
    source = (
        "PMID 12802337. Assume coexpression and common accessible "
        "ligand form. Borrow ADIPOR1 1/(U T) capture and 2 T dwell "
        "on a closed pulse of zinc-loaded surface receptors."
    )


class AdipoCeramidase(Component):
    source = (
        "PMC5595237 purified ADIPOR2, PMC7564167 approximately "
        "20-fold stimulation. Use ratio only. Assume dilute basal "
        "0.05/(U T) to give unit stimulated hazard at 1 U occupied "
        "receptor. Buffered water and prompt product redistribution "
        "to cytosolic consumers. Surface ceramide pulse separate from ER."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    basal = parameter(0.05 / (U * T), nonnegative=True)
    gain = parameter(20, nonnegative=True)
    split = cycle(rate=basal * (free + gain * bound) * substrate,
                  per_cycle=[move(1, substrate, base), form(1, acid)], publish_extent=True)


free, bound, ceramide = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_adipor2", "adiponectin_adipor2", "surface_ceramide_d18_1_c18_0",
))
parts: tuple[Component, ...] = (
    AdipoTwoBinding(site=free, free=ligand, bound=bound),
    AdipoCeramidase(free=free, bound=bound, substrate=ceramide, base=lipid, acid=acid),
    Access(pool=ligand).named("adiponectin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
