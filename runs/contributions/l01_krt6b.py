"""Type II K6b draws on the same type I K17 cohort as K75.

P04259 and PMID 9618173 support a K6b/K17 expression pair in human
epithelia. Assume matched dimer formation, with K75 present only
in the optional mixed comparison. No inference of universal partner
preference. Keep homotypic dimer pairing for the tetramer step.

At fixed K17 vary K6b and compare K75 incorporation and periplakin
capture. Count one K17 per dimer of either type and two per new
contact. K6b incorporation extent counts two K6b per contact even
when the shared contact changes occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_krt75 import FollicularAssembly, k17
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class K6bAssembly(FollicularAssembly):
    source = (
        "PMID 9618173. Borrow K75 unit-input 1 T dimer formation "
        "and 0.5/(U T) incorporation. Assume equal shared contact yield."
    )


class K17Allocation(Component):
    source = "Allow two type II encounters at unit partner amounts per T."
    partner: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(partner, capacity=limit * partner, grant=proportional)


k6b = cell.stock(cytosol, "soluble_krt6b", U)
dimer = cell.stock(cytosol, "krt17_krt6b_dimer", U)
parts: tuple[Component, ...] = (
    K17Allocation(partner=k17),
    K6bAssembly(type_i=k17, type_ii=k6b, dimers=dimer, contacts=accessible),
)
start: dict[Stock, Quantity] = {k6b: 0 * U, dimer: 0 * U}
