"""An epithelial ER pro-CDH1 pulse with luminal glycans already present.
Compare triple-mark formation and CTNNB1 capture at equal precursor.
Count one ADP per installed phosphate including partial forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_procdh1 import precursor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CadherinTailTransfer(Component):
    source = (
        "Reactome R-HSA-9933380 ER p-3S product. Lickert et al 2000 "
        "CK2 phosphorylation and increased beta-catenin binding. Assign "
        "all three events to effective cytosolic CK2 provisionally. "
        "Count modifications without specifying order. Resolve only the "
        "high-affinity loading route. Assume 1/T per stage at unit kinase "
        "and saturating ATP with half response at 1 U ATP."
    )
    kinase: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * kinase * before * atp / (1 * U + atp),
                     per_cycle=[move(1, before, after), move(1, atp, adp)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_ck2", U)
bare, mono, double = (cell.stock(cytosol, f"er_procdh1_{n}p", U) for n in range(3))
parts: tuple[Component, ...] = (
    *(CadherinTailTransfer(kinase=active, before=a, after=b, atp=atp_c, adp=adp_c)
      .named(f"cdh1_tail_transfer_{n}") for n, (a, b) in enumerate(
          ((bare, mono), (mono, double), (double, precursor)), 1)),
    synthesis(active, 0.05 * U / T, source="Assume steady assembly of one cytosolic U."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from Golgi branch."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, mono: 0 * U, double: 0 * U}
