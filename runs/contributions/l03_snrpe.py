"""P62304 333291 (IDA), 333288 (NAS). Human tri-snRNP PDB 6QW6.
Count one SmE in each of U4 and U5, leaving U6 on its LSm route.
Existing complete particles already contain their SmE. A pulse here
feeds supplementary particles. Track tri-particle commitment rather
than inferring an RNA processing time from assembly alone.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_rpap3 import u5_sets
from runs.contributions.l04_u46 import u4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmEPlacement(Component):
    source = (
        "P62304. Assume one stable SmE per otherwise available set. Pool "
        "SMN-dependent assembly and U4 import. U5 remains subject to the "
        "existing RPAP3 step. Equal assumed recruitment on the 1 T scale "
        "of particle recycling. SmE stays with its particle during reuse."
    )
    available: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bind4 = parameter(1 / (U * T), nonnegative=True)
    bind5 = parameter(1 / (U * T), nonnegative=True)
    mature4 = cycle(rate=bind4 * available * first,
                    per_cycle=[spend(1, available), spend(1, first), form(1, nuclear)],
                    publish_extent=True)
    prepare5 = cycle(rate=bind5 * available * second,
                     per_cycle=[spend(1, available), spend(1, second), form(1, precursor)],
                     publish_extent=True)


sme = cell.stock(cytosol, "free_snrpe", U)
first = cell.stock(cytosol, "u4_sets_without_sme", U)
second = cell.stock(cytosol, "u5_sets_without_sme", U)
placement = SmEPlacement(available=sme, first=first, second=second, nuclear=u4, precursor=u5_sets)
parts: tuple[Component, ...] = (placement,)
# Compare one vs two U SmE with both partner sets present and PAQosome supplied.
# No new free SmE pulse or turnover of existing particles by default here.
start: dict[Stock, Quantity] = {sme: 0 * U, first: 1 * U, second: 1 * U}
