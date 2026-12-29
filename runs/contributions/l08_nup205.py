"""Build the Reactome NUP93 precursor from a limiting NUP205 pulse.

Q92621, PMID 15229283 and Reactome R-HSA-9634166. Treat the NUP155,
NUP35 and NUP93 complement as a preassociated set. Adopt one NUP205
per set to match this Reactome representation. This yields 32 NUP205
per completed pore in l08_nup93. Do not infer identical inner-ring copy
numbers from this coarse model. Xenopus inner-ring cryo-EM resolved two
NUP205 per four NUP93 (doi:10.1038/s41422-022-00633-x).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_nup93 import nup93
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Nup205Completion(Component):
    source = (
        "Assume stable capture over the postmitotic pulse with one T "
        "completion at 32 U NUP205. Leave NUP188 to its own downstream "
        "scaffold step. No compensatory binding assumed."
    )
    partners: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (32 * U * T), nonnegative=True)
    join = cycle(rate=association * subunit * partners,
                 per_cycle=[spend(1, subunit), move(1, partners, complete)],
                 publish_extent=True)


partners = cell.stock(cytosol, "nup93_nup35_nup155_sets", U)
subunit = cell.stock(cytosol, "free_nup205", U)
route = Nup205Completion(partners=partners, subunit=subunit, complete=nup93)
# Owner policies: l08_tmem209 also holds free NUP205 and hands held
# copies to the same partner sets.
parts: tuple[Component, ...] = (
    route, Access(pool=subunit).named("nup205_free_access"),
    Access(pool=partners).named("nup205_partner_set_access"),
)
# At equal partner and pore seed supply vary subunit and track NUP62
# recruitment. Count a copy per module and 32 per completed scaffold.
start: dict[Stock, Quantity] = {partners: 0 * U, subunit: 0 * U}
