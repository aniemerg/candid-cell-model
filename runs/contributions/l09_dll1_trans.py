"""R-HSA-1980074, PMID 16093323. Select sender DLL1 and MIB2,
using an optional opposing NOTCH1 boundary pool. Distinct from
receiver-side DLL4, JAG1 and this cell's own receptor. Compare
Hrs arrival and dynamin availability with fixed surface DLL1.
Each contact carries one receptor and ligand. Count one Ub after
tagging through internalization as the first NEURL1B route package.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_mib2 import active, surface, internal, loaded, idle, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeltaTransContact(InhibitorBinding):
    source = "Assume one trans contact at 1/(U T) and 0.5/T escape before marking."


class DeltaPull(Component):
    source = (
        "Use UBE2D as a proxy for the single transfer at 1/(U² T). "
        "Assume receptor separation accompanies entry at 1/(U T), "
        "with one dynamin GTP budget as in l09_mib2. Retain the "
        "opposing membrane remainder and incoming ectodomain "
        "separately. No assignment of neighboring S2 cleavage."
    )
    pair: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ecto: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * pair * donor * ligase,
                 per_cycle=[move(1, pair, tagged), move(1, donor, spent)], publish_extent=True)
    enter = cycle(rate=uptake * tagged * dynamin,
                  per_cycle=[move(1, tagged, internal), move(1, dynamin, idle),
                             form(1, ecto), form(1, stub), form(1, gdp), form(1, pi)])


opposing, pair, tagged, ecto, stub = states = tuple(cell.stock(cytosol, name, U) for name in (
    "opposing_notch1", "sender_dll1_notch1", "sender_ub_dll1_notch1",
    "sender_endosomal_notch1_ectodomain", "opposing_notch1_remainder",
))
parts: tuple[Component, ...] = (
    DeltaTransContact(inhibitor=surface, partner=opposing, bound=pair),
    DeltaPull(pair=pair, ligase=active, donor=charged, spent=e2, tagged=tagged, dynamin=loaded,
              idle=idle, gdp=gdp, pi=phosphate_c, internal=internal, ecto=ecto, stub=stub),
    Access(pool=pair).named("sender_dll1_notch1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
