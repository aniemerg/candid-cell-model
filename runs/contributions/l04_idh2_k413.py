"""R-HSA-9854415. Use the curated human dimer stoichiometry,
two K413 acetylations per completed event, protons buffered.
PMID 28536275 supports a loss of IDH2 activity with K413
acetylation. Assume complete inactivity and retain the modified
pair as two chain equivalents without resolving dissociation.
Use only ordinary NADP-dependent IDH2. No new ACAT1 supply.

At fixed matrix substrate compare transfer enabled and disabled
for NADPH production and citrate competition. Count active and
modified pairs twice in chain totals and one CoA per acetyl lost.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_acat1 as writer, l03_idh2 as target
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class IdhAcetylation(Component):
    source = (
        "Assume side activity 1% of thiolysis turnover at unit IDH2. "
        "Approximate successive donor encounters by two 1 U saturation terms."
    )
    enzyme: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    k = parameter(0.01 / (U * T), nonnegative=True)
    _fraction = donor / (1 * U + donor)
    transfer = cycle(rate=k * enzyme * active * _fraction * _fraction,
                     per_cycle=[move(1, active, marked), move(2, donor, free)], publish_extent=True)


marked = cell.stock(matrix, "idh2_dimer_k413ac2", U)
parts: tuple[Component, ...] = (
    Access(pool=target.active).named("idh2_dimer_access"),
    IdhAcetylation(enzyme=writer.active, active=target.active, marked=marked,
                   donor=writer.acetyl_coa, free=writer.coa),
    degradation(marked, target.loss, source="Retire with acetyl marks at the same IDH2 dimer rate."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
