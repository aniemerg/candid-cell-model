"""Q5VWZ2 RHEA:19233. PMID 22399288 identifies a cytosolic
LYPLAL1 splice variant regulating BK S0-S1 deacylation in HEK293.
Restrict this effective reaction to that variant and an accessible
TGN cohort. Keep APT1 as a separate enzyme. Assume direct hydrolysis
with buffered water and protons of the representative thioester
installed by ZDHHC22/23. Reuse l11_zdhhc22 modified-chain allocation.

At matched APT1 and BK input vary competent LYPLAL1. Compare chain
export and potassium flux. Count one free palmitate per retained
chain regenerated, with four chains per assembled surface channel.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_zdhhc22 import modified, palmitate, retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BkDeacylation(Component):
    source = __doc__
    variant: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)  # Borrow APT1 unit hazard.
    hydrolyze = cycle(rate=removal * variant * acylated,
                      per_cycle=[move(1, acylated, bare), form(1, acid)], publish_extent=True)


active = cell.stock(cytosol, "bk_competent_lyplal1", U)
parts: tuple[Component, ...] = (
    BkDeacylation(variant=active, acylated=modified, bare=retained, acid=palmitate),
    synthesis(active, 0 * U / T, source="Optional BK-active splice variant input."),
    degradation(active, 0.05 / T, source="Borrow APT1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
