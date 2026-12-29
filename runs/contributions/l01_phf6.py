"""PHF6 competes for free nucleolar UBTF1 units.

Q8IWS0 and PMID 23229552 support direct PHF6-UBF contact and
reduced rRNA transcription. Select the nuclear interaction because
the tubulin association does not establish a cytoskeletal outcome.
Model reversible loss of recruitment competence while bound during
a short pulse. This is a hypothesis about accessible UBF, without
specifying the basis of the reported protein abundance change.

Compare UBTF1 loading onto SL1-only reserve and subsequent 47S
output with different PHF6 supply. Include captured once in PHF6
and UBTF1 balance. Leave the original free UBTF1 turnover in place.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ubtf_binding import free
from runs.nuclear_inventory import cell, nucleus


class UbfPartition(Component):
    source = (
        "Assume one competent PHF6 per functional UBTF1 unit. "
        "Borrow UbfRecruitment capture and residence scales of "
        "1 T at unit input and 4 T. Reuse its free factor budget."
    )
    factor: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * regulator,
                 per_cycle=[move(1, factor, bound), spend(1, regulator)], publish_extent=True)
    detach = cycle(rate=off * bound, per_cycle=[move(1, bound, factor), form(1, regulator)])


phf6 = cell.stock(nucleus, "nucleolar_phf6", U)
bound = cell.stock(nucleus, "phf6_ubtf1", U)
parts: tuple[Component, ...] = (UbfPartition(factor=free, regulator=phf6, bound=bound),)
start: dict[Stock, Quantity] = {phf6: 0 * U, bound: 0 * U}
