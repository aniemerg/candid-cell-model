"""An optional endosome-to-cytosol Ca pulse.

Q8TDD5, PMID 18369318 supports calcium permeability and PMID
21245134 endosomal release. Use UniProtKB lipid activation to
link a permissive, mildly acidic endosomal cohort to PIKfyve
and FIG4. Assume an inwardly rectifying channel under release
drive. Other cations buffered. No obligatory counterion or direct
proton transfer. Compare SERCA and mitochondrial uptake at fixed
lumen calcium and changing PI3P input.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_mtmr6 import bis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalRelease(Component):
    source = (
        "Count assembled MCOLN3 pores and resolve the lipid-dependent "
        "component alone. Assume rapid nondepleting PI(3,5)P2 sampling "
        "with 0.5 U half activation and maximal TRPM1-like clearance "
        "of 1/T at unit channels. Voltage and pH fixed during pulse."
    )
    channel: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    release = flow(source=lumen, target=cyt,
                   rate=permeability * channel * lumen * lipid / (0.5 * U + lipid),
                   publish_total=True)


active = cell.stock(cytosol, "endosomal_active_mcoln3", U)
lumen = cell.stock(cytosol, "endosomal_lumen_calcium", U)
route = EndosomalRelease(channel=active, lipid=bis, lumen=lumen, cyt=calcium)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume unit channel cohort replacement."),
    degradation(active, 0.1 / T, source="Borrow TRPM1 10 T residence."),
)
# Include the separate lumen aliquot in the shared calcium total.
start: dict[Stock, Quantity] = {active: 1 * U, lumen: 0 * U}
