"""R-HSA-9861642, PMID 31735643. NEK1 phosphorylates ME1 at
Ser336. PGAM5 opposes that modification. Consider the subset of
soluble unacetylated monomers accessible to outer membrane PGAM5
and treat phosphorylation as exclusion from the active dimer cohort.
Leave Lys337 acetylation outside this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_me1_assembly import monomer
from runs.contributions.l09_pgam5 import Ser13Hydrolysis, active, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ser336Transfer(Component):
    source = (
        "One ATP per S336 mark. Use 1 T at unit kinase and "
        "ATP, comparable to the PGAM5 dephosphorylation scale."
    )
    kinase: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=k * kinase * chain * atp,
                 per_cycle=[move(1, chain, marked), move(1, atp, adp)], publish_extent=True)


class Ser336Hydrolysis(Ser13Hydrolysis):
    source = (
        "Borrow the PGAM5-S unit phosphatase slope with water "
        "buffered. Accessibility of this isoform to ME1 is assumed."
    )


kinase = cell.stock(cytosol, "available_cytosolic_nek1", U)
marked = cell.stock(cytosol, "me1_ps336", U)
parts: tuple[Component, ...] = (
    Ser336Transfer(kinase=kinase, chain=monomer, marked=marked, atp=atp_c, adp=adp_c),
    Ser336Hydrolysis(enzyme=active, marked=marked, permissive=monomer, pi=phosphate_c),
    Access(pool=monomer).named("me1_s336_access"),
    synthesis(kinase, 0 * U / T, source="Optional cytosolic NEK1 pulse."),
    degradation(kinase, 0.05 / T, source="Borrow PGAM5 20 T lifetime."),
)
# Compare dimer recruitment and new NADPH with PGAM5 present
# or absent. Add marked chains once to monomer balance. Marking
# minus hydrolysis equals retained phosphates for the new cohort.
start: dict[Stock, Quantity] = {kinase: 0 * U, marked: 0 * U}
