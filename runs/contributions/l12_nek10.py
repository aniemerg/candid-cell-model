"""Serine autophosphorylation within a supplied NEK10 cohort.

Q6ZWH5 row 500937 (IEA, RHEA:17989). PMID 31124786 Fig 5B demonstrates
trans serine phosphorylation of NEK10 in vitro. Pool one effective site
per molecule. Keep kinase competence equal in both states. Do not assign
the activity change associated with Tyr644 to the serine mark. The
downstream coupling is via shared ATP demand and ADP return only.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nek10TransPhosphorylation(Component):
    source = (
        "Assume a well-mixed soluble cohort, both states able to mark "
        "another molecule. Use the dilute encounter law, catalytic hazard "
        "0.5/T at unit enzyme and ATP. Count only substrate conversion. "
        "Ignore serine dephosphorylation during the pulse and include "
        "bound phosphate in material exported on protein loss."
    )
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    available = share(unmarked, capacity=ceiling * unmarked, grant=proportional)
    phosphorylate = cycle(
        rate=activity * (unmarked + marked) * unmarked * atp,
        per_cycle=[spend(1, unmarked), spend(1, atp), form(1, marked), form(1, adp)],
        publish_extent=True,
    )


unmarked = cell.stock(cytosol, "nek10_unmarked", U)
marked = cell.stock(cytosol, "nek10_serine_phosphate", U)
transfer = Nek10TransPhosphorylation(unmarked=unmarked, marked=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    transfer,
    synthesis(unmarked, 0 * U / T, source="No continuing supply in the pulse comparison."),
    degradation(unmarked, 0.05 / T, source="Assume 20 T mean lifetime of active kinase."),
    degradation(marked, 0.05 / T, source="Assume no turnover bias from the serine mark."),
)
# Add unmarked kinase and vary its marked fraction at fixed total protein.
start: dict[Stock, Quantity] = {unmarked: 0 * U, marked: 0 * U}
