"""Recover an existing inhibited E1 cohort and its phosphate in the matrix.

R03 Q9P2J9 GO:0004741 (ISS 732651), matrix TAS 732661. In mammalian
PDC assays, additional phosphorylated sites slowed overall PDP2c action
(PMID 14644048). Restrict this calculation to a single inhibitory phosphate
per modeled PDH equivalent. A multisite cohort would need distinct states
and separately informed rates. Assume permissive Mg and buffered water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import pdc, phosphorylated
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PDHRecovery(Component):
    source = (
        "EC 3.1.3.43, one free phosphate per E1 dephosphorylation. "
        "Use a low-substrate approximation. At 1 U PDP2 choose an "
        "illustrative recovery half-time of 1 T in the absence of kinase, "
        "so a 4 T observation spans four half-times."
    )
    enzyme: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.693 / (U * T), nonnegative=True)
    restore = cycle(
        rate=activity * enzyme * inhibited,
        per_cycle=[spend(1, inhibited), form(1, active), form(1, pi)],
        publish_extent=True,
    )


pdp2 = cell.stock(matrix, "active_pdp2", U)
supply = synthesis(pdp2, 0.05 * U / T, source="Effective matrix arrival balanced at 1 U.")
loss = degradation(pdp2, 0.05 / T, source="Assume slow 20 T lifetime relative to recovery.")
recovery = PDHRecovery(enzyme=pdp2, inhibited=phosphorylated, active=pdc, pi=phosphate)
parts: tuple[Component, ...] = (supply, loss, recovery)
start: dict[Stock, Quantity] = {pdp2: 1 * U}
