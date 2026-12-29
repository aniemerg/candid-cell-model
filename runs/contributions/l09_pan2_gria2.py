"""Q504Q3 R-HSA-430021, PMID 14583602 human PABP-stimulated
deadenylation. Resolve an optional long-tail subset of the neuronal
CPEB3-GRIA2 cohort before l04_tob1. Assume a PABP-coated 200-A tail
accessible while CPEB3 remains on the UTR. No PAN2 target preference
inferred. Replace an equal amount of initial 80-A complex when
comparing GluA2 translation and ALDH2 deadenylation. One GRIA2
and CPEB3 persist through handoff. Full shortening yields 188 AMP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_pan2 import active
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_cpeb3 import held
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FirstTrim(Component):
    source = (
        "Select a committed initial trimming cohort. Split the "
        "2 T mean at unit enzyme from l04_pan2 into 1 T capture "
        "and 1 T processing. Return one PAN2 and two PAN3 as "
        "assembled enzyme. Buffer water and retain the RNA body."
    )
    enzyme: Stock = reads_amount(U)
    long_tail: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    process = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * enzyme * long_tail,
                   per_cycle=[move(1, long_tail, occupied), spend(1, enzyme)])
    shorten = cycle(rate=process * occupied,
                    per_cycle=[move(1, occupied, trimmed), form(1, enzyme), form(120, amp)],
                    publish_extent=True)


long_tail = cell.stock(cytosol, "cpeb3_gria2_200a", U)
occupied = cell.stock(cytosol, "pan2_pan3_cpeb3_gria2", U)
parts: tuple[Component, ...] = (
    FirstTrim(enzyme=active, long_tail=long_tail, occupied=occupied, trimmed=held, amp=amp),
)
start: dict[Stock, Quantity] = {long_tail: 0 * U, occupied: 0 * U}
