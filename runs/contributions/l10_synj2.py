"""SYNJ2 dephosphorylation of cytosol-facing plasma membrane lipid.

O15056 GO:0004439 IDA 30162, RHEA:22764. Count the 5-phosphatase
step separately from other SYNJ2 activities. PMID 23076136, in vitro
regulation of SYNJ2 activity, motivates tracking competent enzyme rather
than all protein. Pool recruitment and activation into effective supply.
Assume water buffered, phosphate released to cytosol and no acyl selectivity.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneHydrolysis(Component):
    source = (
        "Assume linear low occupancy with 2 T mean hydrolysis time at "
        "1 U enzyme, allowing competition with phospholipase access."
    )
    enzyme: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bis, capacity=limit * bis, grant=proportional)
    hydrolyze = cycle(
        rate=activity * enzyme * bis,
        per_cycle=[spend(1, bis), form(1, mono), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_synj2", U)
pip2 = cell.stock(cytosol, "pm_pip2", U)
reaction = MembraneHydrolysis(enzyme=active, bis=pip2, mono=pm_pi4p, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume surface arrival balances initial loss."),
    degradation(active, 0.1 / T, source="Assume mean active lifetime 10 T."),
)
# Defined surface pulse distinct from ciliary lipid. Follow ORP6 exchange.
start: dict[Stock, Quantity] = {active: 1 * U, pip2: 1 * U}
