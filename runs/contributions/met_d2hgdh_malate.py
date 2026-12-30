"""D2HGDH oxidizes D-malate to oxaloacetate with two ETF reductions.

PMID 33431826, apparent human D-malate Km 0.17 mM. Use 1 mM/U
as in l03_d2hgdh to obtain 0.17 U. Count a separate D substrate.
The L-malate shared with MDH2 and the citrate carrier is untouched.
Borrow the 1/T reference and 2 U aggregate ETF midpoint of the
D-2-hydroxyglutarate route. Assume the same acceptor applies to
D-malate. Spend two oxidized ETF and return two one-electron radicals
for ETFDH per oxaloacetate entering the shared matrix pool. Count
FAD as enzyme-bound. No D-malate source or steady flux is implied.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.5 of
the reference turnover, giving 0.5/T, and escape at 1
times turnover. Use the assay midpoint (0.17 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_d2hgdh import active as enzyme
from runs.contributions.l03_pdk4 import oxaloacetate as product
from runs.contributions.l10_etf import oxidized as etf
from runs.contributions.l10_etf import radical
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion33431826(Component):
    source = (
        "PMID:33431826. Q8N465, ETF assignment from PMID 31349060. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    etf: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    bound_33431826: Stock = reads_amount(U)
    midpoint = parameter(0.17 * U, within=(0.000001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    half_etf = parameter(2 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * substrate,
        per_cycle=[move(1, enzyme, bound_33431826), spend(1, substrate)],
    )
    release = cycle(
        rate=off * bound_33431826,
        per_cycle=[move(1, bound_33431826, enzyme), form(1, substrate)],
    )
    convert = cycle(
        rate=turnover * bound_33431826 * etf / (half_etf + etf),
        per_cycle=[
            move(1, bound_33431826, enzyme),
            spend(2, etf),
            form(1, product),
            form(2, radical),
        ],
        publish_extent=True,
    )


substrate = cell.stock(matrix, "d_malate", U)
bound_33431826 = cell.stock(matrix, "d2hgdh_malate_bound_substrate_33431826", U)
parts: tuple[Component, ...] = (
    Conversion33431826(
        enzyme=enzyme, substrate=substrate, etf=etf,
        product=product, radical=radical, bound_33431826=bound_33431826,
    ).named("met_d2hgdh_malate_33431826"),
    Access(pool=bound_33431826, ceiling=4 / T).named("met_d2hgdh_malate_33431826_bound_access"),
)
start: dict[Stock, Quantity] = {
    substrate: 0 * U,
    bound_33431826: 0 * U,
}
