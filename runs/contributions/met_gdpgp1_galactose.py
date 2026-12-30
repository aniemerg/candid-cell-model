"""Cytosolic GDPGP1 can cleave GDP-L-galactose at the expense of GDP-glucose repair.

PMID 21507950, GDP-L-galactose Km 12 micromolar at 31 degrees C.
Use 100 micromolar/U as for GDP-glucose in l10_gdpgp1 to obtain
0.12 U. Assume orthophosphate dependence, 1 U phosphate midpoint
and 1/T turnover reference from that activity. The sugar retains
the L configuration and stays out of D-galactose salvage. The GDP
returns to the shared guanylate pool. Treat the nucleotide sugar as
a conditional assay cohort without asserting endogenous production.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.5/T, and escape at 1
times turnover. Use the assay midpoint (0.12 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_gdpgp1 import active as enzyme
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion21507950(Component):
    source = (
        "PMID:21507950. Q6ZNW5 human GDPGP1 phosphorolysis. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    bound_21507950: Stock = reads_amount(U)
    midpoint = parameter(0.12 * U, within=(0.000001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * donor,
        per_cycle=[move(1, enzyme, bound_21507950), spend(1, donor)],
    )
    release = cycle(
        rate=off * bound_21507950,
        per_cycle=[move(1, bound_21507950, enzyme), form(1, donor)],
    )
    convert = cycle(
        rate=turnover * bound_21507950 * pi / (half + pi),
        per_cycle=[
            move(1, bound_21507950, enzyme),
            spend(1, pi),
            form(1, product),
            form(1, gdp),
        ],
        publish_extent=True,
    )


donor = cell.stock(cytosol, "gdp_l_galactose", U)
product = cell.stock(cytosol, "l_galactose_1_phosphate", U)
bound_21507950 = cell.stock(cytosol, "gdpgp1_galactose_bound_donor_21507950", U)
parts: tuple[Component, ...] = (
    Conversion21507950(
        enzyme=enzyme, donor=donor, pi=pi,
        product=product, gdp=gdp, bound_21507950=bound_21507950,
    ).named("met_gdpgp1_galactose_21507950"),
    Access(pool=bound_21507950, ceiling=4 / T).named("met_gdpgp1_galactose_21507950_bound_access"),
)
start: dict[Stock, Quantity] = {
    donor: 0 * U,
    product: 0 * U,
    bound_21507950: 0 * U,
}
