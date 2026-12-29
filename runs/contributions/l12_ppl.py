"""Cortical recruitment and intermediate-filament linkage are separable.

R03 O60437 55680 (desmosome, IEA), 863986 (IF colocalization, IBA).
PMID 15654952 reports direct actin association and membrane localization
of human periplakin. PMID 12432088 maps IF binding to its C terminus in
keratinocytes and binding assays. Model only intact protein. Use accessible
keratin sites, distinct from the IF-bound plectin molecules in l12_linc.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeriplakinRecruitment(Component):
    source = (
        "Assume abundant junctional membrane and a recruitment component "
        "proportional to available cortical actin, using pooled polymer as "
        "a proxy. Permit weaker actin-independent recruitment. Hypothesize "
        "that IF capture delays release until unbinding. Borrow the 1 U "
        "capture and 0.4/T release scales of l12_linc. No force or protein "
        "turnover during the short redistribution comparison."
    )
    polymer: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(local, capacity=ceiling * local, grant=proportional)
    basal = parameter(0.1 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.4 / T, nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    arrive = flow(source=mobile, target=local, rate=(basal + recruitment * polymer) * mobile)
    leave = flow(source=local, target=mobile, rate=departure * local)
    engage = cycle(rate=capture * local * accessible,
                   per_cycle=[spend(1, local), spend(1, accessible), form(1, linked)])
    detach = cycle(rate=release * linked,
                   per_cycle=[spend(1, linked), form(1, local), form(1, accessible)])


mobile = cell.stock(cytosol, "periplakin_mobile", U)
local = cell.stock(cytosol, "periplakin_junctional", U)
accessible = cell.stock(cytosol, "keratin_contact_sites", U)
linked = cell.stock(cytosol, "periplakin_keratin_links", U)
partition = PeriplakinRecruitment(
    polymer=filament, mobile=mobile, local=local, accessible=accessible, linked=linked,
)
parts: tuple[Component, ...] = (partition,)
# At this unit starting amount local + linked gives the recruited amount
# and its numerical fraction. Each link leaves one fewer accessible site.
start: dict[Stock, Quantity] = {mobile: 1 * U, local: 0 * U, accessible: 1 * U, linked: 0 * U}
