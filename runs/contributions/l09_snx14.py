"""Q9Y5W7. PMID 25795301 reports Gαs sequestration without GAP
activity in the 5-HT6 receptor context. Select unphosphorylated
SNX14 and test accessibility of the shared mobile Gαs-GTP pool.
Compare ADCY1 output at fixed calcium and activated Gs input.
One held complex retains one Gαs, GTP and SNX14. Exclude receptor
trafficking and any conclusion about a specific lipid ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adrb2 import active, resting, phosphate_c
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GsCapture(InhibitorBinding):
    source = (
        "Assume 1/(U T) encounter and 0.5/T escape of intact active "
        "Gαs. Block cyclase access only during contact."
    )


class GsRelease(Component):
    source = (
        "Preserve l12_adrb2 intrinsic 1/T GTPase rate while held. "
        "Assume immediate loss of contact on GDP formation. Water buffered."
    )
    bound: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * bound,
                      per_cycle=[move(1, bound, gdp), form(1, reader), form(1, pi)])


free = cell.stock(cytosol, "mobile_snx14", U)
held = cell.stock(cytosol, "snx14_gas_gtp", U)
parts: tuple[Component, ...] = (
    GsCapture(inhibitor=free, partner=active, bound=held),
    GsRelease(bound=held, reader=free, gdp=resting, pi=phosphate_c),
    Access(pool=free).named("snx14_access"),
    Access(pool=active).named("gas_gtp_access"),
    Access(pool=held).named("snx14_gas_access"),
    synthesis(free, 0 * U / T, source="Optional accessible SNX14 cohort."),
    degradation(free, 0.1 / T, source="Assume five contact lifetimes for free SNX14."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
