"""OmniPath P23471 to Q9NRY4. At matched ABL2 and RASA1,
vary accessible receptor phosphatase and compare p190A:RASA1
and RhoA reset. Each dephosphorylation returns one unbound
p190A and one free phosphate. Count RASA1 only in the localized
complex. No assumption about tissue behavior.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l12_arhgap35 import marked, gap, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ExposedTyrosine(Component):
    source = (
        "PMID 16513268 direct p190 pY1105 removal in vitro, mouse "
        "brain context. Transfer to a conditional human membrane "
        "PTPRZ1 cohort with cytosolic access. Assume RASA1 shields "
        "the mark until dissociation. Match 1/T ABL2 phosphorylation "
        "at unit inputs under dilute load. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    erase = cycle(rate=activity * enzyme * substrate,
                  per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "membrane_active_ptprz1", U)
parts: tuple[Component, ...] = (
    ExposedTyrosine(enzyme=active, substrate=marked, product=gap, phosphate=phosphate_c),
    Access(pool=marked).named("arhgap35_py1105_access"),
    # Loss here and pleiotrophin occupancy in l02_sdc3_ptn both draw on active PTPRZ1.
    Access(pool=active).named("membrane_active_ptprz1_access"),
    synthesis(active, 0 * U / T, source="Optional membrane receptor input."),
    degradation(active, 0.1 / T, source="Borrow ABL2 active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
