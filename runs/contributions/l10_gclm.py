"""MAR04324, RHEA:13286. Treat l06_cth.gcl as active GCLC:GCLM.

CTH supplies cysteine. GSS consumes the gamma-glutamylcysteine product
of GCL. Its reduced glutathione can now transiently inactivate GCL.
Count one GSH sulfur and one holoenzyme per occupied site. As in l06_cth
only available sites turn over. Assume protection during brief occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cth import gcl, gsh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndProductFeedback(Component):
    source = (
        "PMID 9637733, purified recombinant human holoenzyme, alpha-aminobutyrate "
        "assay. Transfer noncompetitive inhibition qualitatively to cysteine "
        "ligation. Assume one inhibitory GSH with 1 U half occupancy and "
        "1 T dwell, short compared with free enzyme lifetime of 10 T."
    )
    available: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * available * reduced,
                 per_cycle=[spend(1, available), spend(1, reduced), form(1, occupied)])
    free = cycle(rate=release * occupied,
                 per_cycle=[spend(1, occupied), form(1, available), form(1, reduced)])


bound = cell.stock(cytosol, "gclc_gclm_gsh", U)
feedback = EndProductFeedback(available=gcl, reduced=gsh, occupied=bound)
parts: tuple[Component, ...] = (feedback, Access(pool=gcl).named("gcl_holoenzyme_access"))
start: dict[Stock, Quantity] = {bound: 0 * U}
