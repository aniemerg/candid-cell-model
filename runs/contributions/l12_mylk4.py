"""Q86YV6. PMID 27325775, cardiac RLC phosphorylation and
MLCK4 structure support constitutive catalytic activity independent
of Ca/calmodulin. Assume access to the same Ser15-equivalent cohort
as MYLK3. l12_mylk3 owns the single motor response to total marking.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mylk3 import unmarked, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConstitutiveMark(Component):
    source = (
        "Use equal dilute 0.1/T hazards for MLCK4 and MYLK3 at unit "
        "kinase and ATP to isolate competition for sites. Assume a "
        "0.4/T combined ceiling. Calcium still gates thin filament "
        "exposure independently. Mg and protons buffered."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(0.4 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=transfer * kinase * free * atp,
                   per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_mylk4", U)
reaction = ConstitutiveMark(kinase=enzyme, free=unmarked, marked=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional cardiac enzyme pulse."),
    degradation(enzyme, 0.01 / T, source="Borrow MYLK3 100 T lifetime."),
)
# Both transfer extents contribute once to the fixed MYL2 site total.
start: dict[Stock, Quantity] = {enzyme: 0 * U}
