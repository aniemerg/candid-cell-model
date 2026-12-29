"""One serine pool feeds both ER phosphatidylserine synthases.

P48651 GO:0106245 row 280976 (IDA) and GO:0106258. PMID 19014349
distinguishes purified human PSS1, which accepts both PC and PE, from
intact cells, where little PE use was attributed to PSS1. Use PC as
the intact-cell reference and allow PE recognition as a sensitivity
case. Existing PTDSS2 remains the independent PE route. The Ca-bound
human structures doi:10.1038/s41421-025-00775-3 motivate permissive
luminal Ca and serine access. Assume rapid mixing of released choline.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l02_ptdss2 import ethanolamine, ps
from runs.contributions.l06_asct1 import serine
from runs.contributions.l06_chkb import choline
from runs.contributions.l12_pigg import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pss1Exchange(Component):
    source = (
        "Assume a common donor pocket with half occupancy at 1 U PC. "
        "At unit enzyme, PC and serine, match PTDSS2 initial 0.5 U/T. "
        "Assume half inhibition at 1 U ER PS to represent cellular feedback "
        "without asserting direct inhibition of purified PSS1. Set pe_weight "
        "to one for hypothetical equal PE and PC recognition."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    pe: Stock = reads_amount(U)
    ps: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    ethanolamine: Stock = reads_amount(U)
    pe_weight = parameter(0, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    feedback = parameter(1 / U, nonnegative=True)
    _scale = activity * enzyme * amino / (1 + feedback * ps) / (1 * U + pc + pe_weight * pe)
    use_pc = cycle(
        rate=_scale * pc,
        per_cycle=[spend(1, pc), spend(1, amino), form(1, ps), form(1, choline)],
        publish_extent=True,
    )
    use_pe = cycle(
        rate=_scale * pe_weight * pe,
        per_cycle=[spend(1, pe), spend(1, amino), form(1, ps), form(1, ethanolamine)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_ptdss1", U)
reaction = Pss1Exchange(enzyme=active, amino=serine, pc=er_pc, pe=donor, ps=ps,
                        choline=choline, ethanolamine=ethanolamine)
supply = synthesis(active, 0.1 * U / T, source="Assume steady insertion at 1 U as for PTDSS2.")
loss = degradation(active, 0.1 / T, source="Borrow PTDSS2 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
