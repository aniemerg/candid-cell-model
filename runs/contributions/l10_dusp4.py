"""DUSP4 feedback within the DUSP1 nuclear ERK2 traffic model.

Q13115 PMID 7535768. PMID 21084841 reports ERK phosphorylation
stabilizing MKP-2 without changing its catalytic activity. Collapse
stabilization to one representative phosphate and spend one ATP.
Degradation of marked DUSP4 removes that phosphate from the pulse.
Assume rapid exchange of nuclear nucleotides and phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dusp1 import marked, plain
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearFeedback(Component):
    source = (
        "Borrow DUSP1 effective two-site reset, 0.5/T at unit enzyme. "
        "Assume reciprocal phosphorylation at the same hazard with unit "
        "ERK2 and ATP. Buffer solvent. No induction during this pulse."
    )
    labile: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    phosphorylation = parameter(0.5 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(
        rate=phosphorylation * kinase * labile * atp,
        per_cycle=[move(1, labile, stable), move(1, atp, adp)],
        publish_extent=True,
    )
    reset = cycle(
        rate=hydrolysis * (labile + stable) * kinase,
        per_cycle=[move(1, kinase, inactive), form(2, pi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "labile_dusp4", U)
protected = cell.stock(nucleus, "phospho_dusp4", U)
parts: tuple[Component, ...] = (
    NuclearFeedback(labile=active, stable=protected, kinase=marked, inactive=plain,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=active).named("labile_dusp4_access"),
    synthesis(active, 0 * U / T, source="Optional preinduced nuclear DUSP4 cohort."),
    degradation(active, 0.1 / T, source="Borrow DUSP1 mean lifetime of 10 T."),
    degradation(protected, 0.05 / T, source="Assume phosphorylation doubles lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, protected: 0 * U}
