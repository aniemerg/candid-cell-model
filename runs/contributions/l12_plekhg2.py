"""Q9H7P9, PMID 18045877 and PMC3811901 support Gβγ recruitment
and Rac/Cdc42 activation in cellular assays. Assume a common accessible
dimer cohort. Raising capture at fixed dimer limits trimer recovery.
Each loaded switch replaces a bound GDP with one shared GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_armus import rac
from runs.contributions.l11_fgd5 import gdp as cdc_off, gtp as cdc_on
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DimerExchange(Component):
    source = (
        "Assume reversible 1:1 recruitment with 1 U dissociation scale "
        "and one T residence. Ignore basal exchange. Split a common "
        "1/T catalytic capacity by competing GDP switches at assumed "
        "equal 1 U affinity and saturating free GTP above 1 U."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    r_on: Stock = reads_amount(U)
    c_on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(free, capacity=limit * free, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    km = parameter(1 * U, within=(0.001, 1000))
    recruit = cycle(rate=capture * free * dimer,
                    per_cycle=[move(1, free, bound), spend(1, dimer)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, dimer)])
    load_r = cycle(rate=exchange * bound * r / (km + r + c) * donor / (km + donor),
                   per_cycle=[move(1, r, r_on), move(1, donor, released)], publish_extent=True)
    load_c = cycle(rate=exchange * bound * c / (km + r + c) * donor / (km + donor),
                   per_cycle=[move(1, c, c_on), move(1, donor, released)], publish_extent=True)


free = cell.stock(cytosol, "free_plekhg2", U)
bound = cell.stock(cytosol, "gbg_plekhg2", U)
parts: tuple[Component, ...] = (
    DimerExchange(free=free, dimer=partner, bound=bound, r=inactive, c=cdc_off,
                  r_on=rac, c_on=cdc_on, donor=gtp, released=gdp),
    synthesis(free, 0.05 * U / T, source="Illustrative supply maintains 1 U unbound."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T, protected on dimer."),
)
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}
