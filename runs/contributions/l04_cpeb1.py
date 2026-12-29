"""PMID 28383716. Human cell data link CPEB1 and GLD4 to GLUT1
tail extension and protein output. Use direction only for a responsive
cytosolic SLC2A1 pulse. The cytosolic enzyme allotment is separate from
nucleolar PAPD5. Represent one encounter with CPEB1 and rapid return
of both factors. RHEA:11332. Use two AMP additions as a tail marker
as in l07_tent4b, not a measured tail length. Mixed tails omitted.

Compare matched short templates at fixed TENT4B with and without
CPEB1 for ER glucose exchange and surface delivery. Count RNA as
short or extended, with two incoming ATP and two PPi per extension.
Assume stable templates over a short interval and lump ER insertion
and folding into ribosome completion. Keep optional ER input off.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_glut1 as transporter, translation as tr
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Glut1Extension(Component):
    source = "Assume initiation-limited extension at 1/T with unit ATP and both unit factors."
    enzyme: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    pyrophosphate: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * U * U * T), nonnegative=True)
    extend = cycle(rate=rate_constant * enzyme * reader * short * atp,
                   per_cycle=[move(1, short, long), spend(2, atp), form(2, pyrophosphate)], publish_extent=True)


enzyme, reader, short, long, busy = (
    cell.stock(cytosol, name, U) for name in (
        "active_cytosolic_tent4b", "available_cpeb1", "slc2a1_short_tail", "slc2a1_long_tail", "slc2a1_ribosomes",
    )
)
cell_short_busy = cell.stock(cytosol, "slc2a1_short_ribosomes", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic GLD4 supply."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T lifetime from PARN."),
    Glut1Extension(enzyme=enzyme, reader=reader, short=short, long=long, atp=atp_c, pyrophosphate=ppi),
    # Assume half the ordinary initiation rate on short templates.
    tr.Translation(message=short, free=tr.free, engaged=cell_short_busy,
                   product=transporter.er, loading=0.5 / (U * T)).named("slc2a1_basal"),
    tr.Translation(message=long, free=tr.free, engaged=busy, product=transporter.er).named("slc2a1_extended"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, reader, short, long, busy, cell_short_busy)}
