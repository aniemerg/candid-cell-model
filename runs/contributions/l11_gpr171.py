"""Conditional BigLEN input in a GPR171-positive neural cell.

Seed receptor and external peptide together with the Gi2 pulse. Compare
RGS17 turnover and S1PR1 exchange with peptide omitted. Bound contributes
once each to receptor and peptide balances. Reuse the Gi2 allocation in
l08_s1pr1, including GDP-bound and GTP-bound heterotrimers in both subunit sums.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BigLenResponse(Component):
    source = (
        "R03 O14626 21809. PMID 24043826 mouse hypothalamic and cell "
        "assays support BigLEN and Gi/o. ATP served as a positive control "
        "via another receptor. Assume conserved peptide response, coupling "
        "to the available Gi2 isoform and stable receptor during this pulse. "
        "Borrow synthetic 2 T residence, unit-input binding and exchange "
        "times of 1 T from S1PR1 pending human data."
    )
    peptide: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * free * peptide,
                 per_cycle=[move(1, free, bound), spend(1, peptide)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, free), form(1, peptide)])
    signal = cycle(rate=exchange * bound * ready * gtp,
                   per_cycle=[move(1, ready, active), move(1, gtp, gdp)],
                   publish_extent=True)


peptide = cell.stock(cytosol, "biglen_outside", U)
free = cell.stock(cytosol, "surface_gpr171", U)
bound = cell.stock(cytosol, "biglen_gpr171", U)
response = BigLenResponse(peptide=peptide, free=free, bound=bound,
                          ready=resting, active=active, gtp=gtp, gdp=gdp)
parts: tuple[Component, ...] = (response,)
start: dict[Stock, Quantity] = {peptide: 0 * U, free: 0 * U, bound: 0 * U}
