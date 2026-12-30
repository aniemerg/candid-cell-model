"""Optional mitochondrial OXCT2 cohort draws succinyl-CoA away from SUCLA2.

Human testis expression and sperm midpiece localization in PMID 11756565
motivate an optional germ-cell context. R03 Q9BYC2 IDA 662390 supports
mitochondrial location. Assume matrix access. Use acetoacetate supplied
by l06_auh with the MMUT donor pulse and compare ligase ATP production.
Tissue coexpression of all these inputs is an illustrative assumption.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l06_auh import acetoacetate
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KetoneCoATransfer(Component):
    source = (
        "R03 Q9BYC2 GO:0008260 IEA 662385–6 and GO:0046952 IEA 662388. "
        "Assume acetoacetate as the 3-oxo acid and forward transfer during "
        "an initially product-free pulse. Collapse enzyme-CoA intermediate. "
        "Choose 2 T donor residence at unit enzyme and ketone, with 2/T "
        "shared turnover ceiling. Omit subsequent thiolysis and reversal."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)
    transfer = cycle(
        rate=activity * active * donor * ketone,
        per_cycle=[move(1, donor, spent), move(1, ketone, activated)], publish_extent=True,
    )


active = cell.stock(matrix, "active_oxct2", U)
acetoacetyl = cell.stock(matrix, "acetoacetyl_coa", U)
enzyme = KetoneCoATransfer(
    active=active, donor=succinyl, spent=succinate, ketone=acetoacetate, activated=acetoacetyl,
)
# OXCT2 forms a 2-chain enzyme. Mature OXCT2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
oxct2_assembly = homomer(
    "OXCT2", matrix, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.025 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9BYC2 (OXCT2), RHEA:24564, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(oxct2_assembly.chain, 0 * U / T, source="No additional import during this mature enzyme pulse.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic 20 T lifetime from SUCLA2.")
parts: tuple[Component, ...] = (enzyme, supply, loss)
# No germ-cell pulse by default. One CoA remains attached per acetoacetyl product.
start: dict[Stock, Quantity] = {active: 0 * U, acetoacetyl: 0 * U}
parts = (*parts, *oxct2_assembly.parts)
start.update(oxct2_assembly.start)
