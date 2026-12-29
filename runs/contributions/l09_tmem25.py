"""Q86YD3. PMID 31424425 reports late endosomal TMEM25
association with GluN2B and accelerated degradation in neuronal
models. Assume captured receptor tetramers proceed together.
Separate two GluN2B degradation equivalents from two unresolved
GluN1 equivalents. Compare free lysosomal capacity for other cargo
after the same STEP61 input. No change to surface conductance or
assigned proton flux. Resolve only the TMEM25-dependent increment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_step61 import internal
from runs.contributions.l09_reformation import ready, spent
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TmemRetention(InhibitorBinding):
    source = (
        "Pool endosome maturation with a 1 T unit encounter and "
        "2 T residence, one TMEM25 opportunity per tetramer."
    )


class GlunSorting(Component):
    source = (
        "Assume 1 T effective delivery at unit slot availability "
        "and buffered acidic proteolysis over 1 T as for TRAK1. "
        "TMEM25 recycles at handoff, capacity via reformation only."
    )
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=pairing * held * ready,
                    per_cycle=[move(1, held, lumen), form(1, receptor), move(1, ready, spent)])
    process = cycle(rate=removal * lumen,
                    per_cycle=[spend(1, lumen), form(2, residual), form(2, retired)], publish_extent=True)


free = cell.stock(cytosol, "late_endosomal_tmem25", U)
held = cell.stock(cytosol, "tmem25_glun12b", U)
lumen, residual, retired = (cell.stock(lysosome, name, U) for name in (
    "luminal_glun12b", "glun1_residual_equivalents", "glun2b_retired_equivalents",
))
parts: tuple[Component, ...] = (
    TmemRetention(inhibitor=free, partner=internal, bound=held),
    GlunSorting(held=held, receptor=free, ready=ready, spent=spent, lumen=lumen,
                residual=residual, retired=retired),
    Access(pool=free).named("free_tmem25_access"),
    Access(pool=held).named("tmem25_glun_access"),
    synthesis(free, 0 * U / T, source="Optional endosomal TMEM25 pulse."),
    degradation(free, 0.05 / T, source="Borrow 20 T free lifetime from STEP61."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, lumen, residual, retired)}
