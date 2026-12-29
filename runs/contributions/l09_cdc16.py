"""Q13042. Human APC/C EMDB-3386 includes two APC6 and two
APC12 subunits. PMCID PMC2982764 yeast homolog structure supports
dimerization. Resolve those four chains in the existing CDC27
partner supply. Count one CDC16 and one CDC26 in the pair and
two each from kit through all complete APC/C states. Follow
MCC occupancy and securin commitment at fixed CDC20 input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_cdc27 import kit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class ApcSixAssembly(Component):
    source = (
        "Assume CDC26 stabilizes one CDC16 before dimerization. "
        "Choose 1 T unit encounter and 0.5/(U T) pairing so 1 U "
        "paired subunits gives 1 U/T demand. Commit the dimer "
        "to the remaining subunits before CDC27 capture. Preserve "
        "intact APC/C turnover and initial stock."
    )
    six: Stock = reads_amount(U)
    twelve: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    kit: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    stabilize = cycle(rate=binding * six * twelve,
                      per_cycle=[move(1, six, pair), spend(1, twelve)])
    join = cycle(rate=pairing * pair * pair, per_cycle=[spend(2, pair), form(1, dimer)])
    finish = cycle(rate=binding * dimer * rest,
                   per_cycle=[move(1, rest, kit), spend(1, dimer)], publish_extent=True)


six, twelve, pair, dimer, rest = (
    cell.stock(cytosol, name, U) for name in (
        "free_cdc16", "free_cdc26", "cdc16_cdc26", "cdc16_cdc26_dimer",
        "apc_without_cdc16_cdc26_cdc27",
    )
)
parts: tuple[Component, ...] = (
    ApcSixAssembly(six=six, twelve=twelve, pair=pair, dimer=dimer, rest=rest, kit=kit),
    *(synthesis(s, 0.2 * U / T, source="Two per prior 0.1 U/T APC/C kit.")
      for s in (six, twelve)),
    synthesis(rest, 0.1 * U / T, source="Remaining subunits at former kit rate."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (six, twelve, pair, dimer, rest)}
