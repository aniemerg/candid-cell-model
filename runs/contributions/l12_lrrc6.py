"""Q86X45. Fig 4F, doi:10.1016/j.celrep.2016.01.069 supports
association of zebrafish Kurly with Lrrc6. Transfer to human motile
cilia is hypothetical. Represent transient allocation between this
encounter and ZMYND10 (PMC6044906), without claiming site exclusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_zmynd10 import first, second
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cfap298 import cfap298
from runs.contributions.l12_dnaaf11 import paired
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FactorRedistribution(Component):
    source = (
        "Reverse the existing l02_zmynd10 pairing only when clear of "
        "the HSP90 relay. Assume 1 T free-pair lifetime. Borrow 1 T "
        "encounter at 1 U and 1 T residence from l12_cfap298, using "
        "one factor each per contact."
    )
    lrrc6: Stock = reads_amount(U)
    zmynd10: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    kurly: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    separate = cycle(rate=off * pair,
                     per_cycle=[move(1, pair, lrrc6), form(1, zmynd10)])
    encounter = cycle(rate=capture * lrrc6 * kurly,
                      per_cycle=[move(1, lrrc6, contact), spend(1, kurly)], publish_extent=True)
    depart = cycle(rate=release * contact,
                   per_cycle=[move(1, contact, lrrc6), form(1, kurly)])


contact = cell.stock(cytosol, "dnaaf11_cfap298", U)
parts: tuple[Component, ...] = (
    FactorRedistribution(lrrc6=first, zmynd10=second, pair=paired, kurly=cfap298, contact=contact),
    Access(pool=paired).named("lrrc6_zmynd10_access"),
    Access(pool=first).named("lrrc6_access"),
    Access(pool=cfap298).named("cfap298_access"),
)
# At equal DNAH5 precursor input compare downstream readiness as
# ZMYND10 varies. Count CFAP298 free, here and with DNAAF1.
start: dict[Stock, Quantity] = {contact: 0 * U}
