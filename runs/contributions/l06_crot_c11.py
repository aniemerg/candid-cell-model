"""At matched pristanate entry compare C11 delivery to the matrix
across free peroxisomal CoA inputs. One retained C11 ester returns
one local carnitine and consumes one CoA during reverse transfer.
Forward transfer and exchange remain in l08_pristanate_c11.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_pristanate_c11 import active, ester, donor, local
from runs.contributions.l08_acot4 import coa
from runs.contributions.l09_turnover import Access


class CrotReturn(Component):
    source = (
        "MAR00139 Q9UKG9. PMID 10486279 motivates branched substrate "
        "transfer. Mirror forward 1/(U² T) for an assumed unit isolated "
        "quotient, as for l07_crat. No conversion from total human "
        "hepatocyte half-life to active peroxisomal turnover."
    )
    enzyme: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    reverse = parameter(1/(U*U*T), nonnegative=True)
    recover = cycle(rate=reverse * enzyme * stored * free,
                    per_cycle=[move(1, stored, carnitine), move(1, free, chain)], publish_extent=True)


parts: tuple[Component, ...] = (
    CrotReturn(enzyme=active, stored=ester, free=coa, carnitine=local, chain=donor),
    Access(pool=ester).named("peroxisomal_branched_c11_ester_access"),
)
start: dict[Stock, Quantity] = {}
