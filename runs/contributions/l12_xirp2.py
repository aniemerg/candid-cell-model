"""A4UGR9 and PMID 15454575, Xin repeat-mediated F-actin binding
and protection. PMC4376604 distinguishes long repeat-bearing forms
in hair-cell cuticular plates from shorter forms. Use the former
with a finite accessible subset of the existing ACTB polymer. No
effect assigned to TMC1 gating or extracellular CDH2 contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XinCoverage(Component):
    source = (
        "Represent multivalent attachment by two successive contacts "
        "per long-form equivalent, an assumed footprint. Each holds "
        "one polymer unit outside free filament turnover until release. "
        "Assume 1 T initial binding at unit input, 2 T single-contact "
        "residence and 4 T for reinforced attachment as in IPP bridges."
    )
    mobile: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    reinforced: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(single, capacity=limit * single, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loosen = parameter(0.25 / T, nonnegative=True)
    attach = cycle(rate=capture * mobile * polymer,
                   per_cycle=[move(1, mobile, single), spend(1, polymer)])
    leave = cycle(rate=release * single, per_cycle=[move(1, single, mobile), form(1, polymer)])
    secure = cycle(rate=capture * single * polymer,
                   per_cycle=[move(1, single, reinforced), spend(1, polymer)], publish_extent=True)
    relax = cycle(rate=loosen * reinforced, per_cycle=[move(1, reinforced, single), form(1, polymer)])


mobile = cell.stock(cytosol, "long_xirp2", U)
single = cell.stock(cytosol, "long_xirp2_actb", U)
reinforced = cell.stock(cytosol, "long_xirp2_actb_pair", U)
parts: tuple[Component, ...] = (
    XinCoverage(mobile=mobile, polymer=filament, single=single, reinforced=reinforced),
)
# Compare cofilin-mediated monomer return at fixed polymer input. Count
# single + twice reinforced in polymer and each occupied state once in XIRP2.
start: dict[Stock, Quantity] = {mobile: 0 * U, single: 0 * U, reinforced: 0 * U}
