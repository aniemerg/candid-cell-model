"""Q8IXI1 and PMIDs 22396657 and 27605430. Select a Parkin-
dependent disposal cohort. One tracked ubiquitin transfer reports
commitment with further chain processing and extraction implicit.
Only uncommitted RHOT2 undergoes existing basal retirement.

Compare GTP turnover and MFN2 tagging across RHOT2 inputs. Count
one RHOT2 through free, extracted, processing and peptide states.
Count one Ub through charged E2, extracted client and return.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_ub import parkin_p, charged, idle
from runs.contributions.l03_rhot2 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MiroCommitment(Component):
    source = (
        "Borrow MFN2 1/(U² T) Parkin transfer and l09_erad "
        "0.5/(U T) proteasome encounter. Assume rapid deubiquitination "
        "on capture and immediate loss of accessible enzyme on tagging."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * enzyme * substrate * donor,
                per_cycle=[move(1, substrate, tagged), move(1, donor, returned)], publish_extent=True)
    deliver = cycle(rate=capture * capacity * tagged,
                    per_cycle=[move(1, tagged, bound), spend(1, capacity), form(1, ub)])


tagged, bound, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracted_ub_rhot2", "proteasome_rhot2", "rhot2_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    Access(pool=active).named("outer_rhot2_access"),
    MiroCommitment(enzyme=parkin_p, substrate=active, donor=charged, returned=idle,
                   tagged=tagged, capacity=free, bound=bound, ub=ubiquitin),
    Process(bound=bound, free=free, products=products).named("process_rhot2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
