"""Follow one illustrative aldehyde cohort and a finite matrix NAD pool."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import tetramer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AldehydeOxidation(Component):
    source = (
        "R03 P05091 row 125350 (matrix, TAS), rows 125322 and 125324 "
        "(GO:0004029, IDA). Use the packet term definition RHEA:16185 for "
        "the aldehyde and NAD pairs, treating water and protons as buffered. "
        "Assume only assembled ALDH2 contributes, with a synthetic rate per "
        "tetramer and no binding intermediates or substrate specificity."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * substrate * oxidized,
        per_cycle=[spend(1, substrate), spend(1, oxidized), form(1, product), form(1, reduced)],
        publish_extent=True,
    )


aldehyde = cell.stock(matrix, "matrix_aldehyde", U)
carboxylate = cell.stock(matrix, "matrix_carboxylate", U)
nad = cell.stock(matrix, "matrix_nad_plus", U)
nadh = cell.stock(matrix, "matrix_nadh", U)
oxidation = AldehydeOxidation(
    enzyme=tetramer, substrate=aldehyde, product=carboxylate, oxidized=nad, reduced=nadh,
)
parts: tuple[Component, ...] = (
    oxidation,
    # The matrix NAD+ pool is spent by this oxidation and by every matrix
    # dehydrogenase route that imports it, complex I, the branched-chain
    # and pyruvate dehydrogenase routes, ME2, BDH1 and SIRT4 among them,
    # and now by the MP31 capture of l12_mldhr. It had no allocation
    # policy; its owner carries the one policy for it.
    Access(pool=nad, ceiling=1 / T).named("matrix_nad_plus_access"),
)
# Synthetic pulse with fewer oxidized equivalents than aldehydes. Count
# products formed in this cohort only, excluding background products.
start: dict[Stock, Quantity] = {aldehyde: 2 * U, carboxylate: 0 * U, nad: 1 * U, nadh: 0 * U}
