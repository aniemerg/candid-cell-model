"""Cytosolic HAGH releases reduced glutathione from a second thioester.

PMID 8550579 reports apparent Km 29 micromolar for the D-mandeloyl
substrate in recombinant human enzyme. The D-lactoyl ester value
of 187 micromolar is represented by 1 U in l03_hagh, giving 29/187 U
here under the same mapping. Borrow its 2/T turnover reference and
assume available metals. Count the bound glutathione in the intact
ester. Release one GSH and one D-mandelate on hydrolysis without
oxidation. Occupancy competes with the glyoxalase cycle. This is an
assay-comparison substrate with no assigned cellular source or
downstream mandelate turnover.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 1/T, and escape at 1
times turnover. Use the assay midpoint (0.1550802139 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_hagh import hagh as enzyme
from runs.contributions.l06_cth import gsh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion8550579(Component):
    source = (
        "PMID:8550579. Q16775, human glyoxalase II thioesterase. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    bound_8550579: Stock = reads_amount(U)
    midpoint = parameter(0.1550802139 * U, within=(0.000001, 1000))
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * substrate,
        per_cycle=[move(1, enzyme, bound_8550579), spend(1, substrate)],
    )
    release = cycle(
        rate=off * bound_8550579,
        per_cycle=[move(1, bound_8550579, enzyme), form(1, substrate)],
    )
    convert = cycle(
        rate=turnover * bound_8550579,
        per_cycle=[
            move(1, bound_8550579, enzyme),
            form(1, product),
            form(1, gsh),
        ],
        publish_extent=True,
    )


substrate = cell.stock(cytosol, "s_d_mandeloylglutathione", U)
product = cell.stock(cytosol, "d_mandelate", U)
bound_8550579 = cell.stock(cytosol, "hagh_mandeloyl_bound_substrate_8550579", U)
parts: tuple[Component, ...] = (
    Conversion8550579(
        enzyme=enzyme, substrate=substrate, product=product,
        gsh=gsh, bound_8550579=bound_8550579,
    ).named("met_hagh_mandeloyl_8550579"),
    Access(pool=bound_8550579, ceiling=4 / T).named("met_hagh_mandeloyl_8550579_bound_access"),
)
start: dict[Stock, Quantity] = {
    substrate: 0 * U,
    product: 0 * U,
    bound_8550579: 0 * U,
}
