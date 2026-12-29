"""Junction-associated FGD5 supports reversible capture of activated CDC42.

Supply an endothelial CDC42 pulse and l02_polarity junction partners.
GDP, free GTP-bound and scaffold-associated CDC42 sum to the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l02_polarity import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionExchange(Component):
    source = (
        "Q6ZNL6 row 498875 (ISS). PMC6607018 HUVEC experiments support "
        "junctional FGD5 activation of CDC42. Active pool absorbs upstream "
        "recruitment and phosphorylation. Buffer nucleotides. Borrow "
        "l11_iqsec1 nominal 1 T exchange and hydrolysis times at 1 U GEF "
        "for comparison, with no assertion of equal measured rates."
    )
    enzyme: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    activate = flow(source=gdp, target=gtp, rate=exchange * enzyme * gdp)
    reset = flow(source=gtp, target=gdp, rate=hydrolysis * gtp)


class ParCapture(Component):
    source = (
        "nature.com/articles/ncb0800_531, mammalian Par6 associates with CDC42-GTP "
        "and polarity partners. Extend to the existing PARD6G cohort. "
        "For a small CDC42 tracer assume scaffold excess and protection "
        "from hydrolysis until release. Borrow l02_polarity association "
        "and departure scales. Do not infer kinase activity."
    )
    scaffold: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = flow(source=gtp, target=bound, rate=capture * scaffold * gtp, publish_total=True)
    detach = flow(source=bound, target=gtp, rate=release * bound)


active = cell.stock(cytosol, "junctional_active_fgd5", U)
gdp = cell.stock(cytosol, "cdc42_gdp", U)
gtp = cell.stock(cytosol, "cdc42_gtp", U)
bound = cell.stock(cytosol, "par_associated_cdc42_gtp", U)
exchange = JunctionExchange(enzyme=active, gdp=gdp, gtp=gtp)
capture = ParCapture(scaffold=junction, gtp=gtp, bound=bound)
supply = synthesis(active, 0.1 * U / T, source="Net delivery balances loss at 1 U active FGD5.")
loss = degradation(active, 0.1 / T, source="Illustrative active GEF lifetime 10 T.")


class EffectorAccess(Component):
    source = "Allocate free CDC42-GTP between reset and capture at both unit-input demands."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(pool, capacity=ceiling * pool, grant=proportional)


access = EffectorAccess(pool=gtp)
parts: tuple[Component, ...] = (exchange, capture, access, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, gdp: 0 * U, gtp: 0 * U, bound: 0 * U}
