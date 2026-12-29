"""Optional SLC37A2 exchange shares a finite ER phosphate supply.

Vary the two carrier amounts at fixed cytosolic glucose 6-phosphate.
When phosphate delivery limits entry, extra carriers can redistribute
flux between isoforms. Follow lumenal H6PD and the one-for-one return
of inorganic phosphate across the ER membrane.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l10_adpgk import g6p as lumen
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_slc37a1 import PhosphateExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Slc37a2Exchange(PhosphateExchange):
    source = (
        "Q8TED4 RHEA:71535 PMID 21949678 reconstituted G6P/Pi "
        "antiport. Borrow symmetric SLC37A1 1/T turnover at unit "
        "substrates and equal reference volumes. Assume access to "
        "H6PD in a G6PC1-absent context. No direct phosphatase coupling."
    )


active = cell.stock(cytosol, "er_active_slc37a2", U)
parts: tuple[Component, ...] = (
    Slc37a2Exchange(carrier=active, inner=lumen, outer=g6p, luminal_pi=pi, cytosolic_pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional ER SLC37A2 pulse."),
    degradation(active, 0.1 / T, source="Borrow SLC37A1 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
