"""Reactome R-HSA-9816278. Ling et al PMID 17261850 links PIPKI-gamma
and mu1B in polarized epithelial trafficking. Restrict to this route.
Assume PIP5K1C releases at sorting handoff. Borrow AP1B recognition
0.5/(U^2 T) and delivery 0.8/T for either catenin and cleavage state.
Compare competing surface cargo arrival at equal adaptor. Include every
loaded state once in adaptor, clathrin and corresponding cadherin totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l06_cdh1_cleavage as mature, l06_pip5k1c as pro, l08_ap1b as coat
from runs.contributions.l06_ank3 import pair
from runs.contributions.l06_procdh1 import alternative
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasolateralAccess(Component):
    source = "Assume AP1B can attempt two unit cargo encounters per T."
    adaptor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(adaptor, capacity=ceiling * adaptor, grant=proportional)


routes = (
    ("mature_beta", mature.ready_beta, pair),
    ("mature_gamma", mature.ready_gamma, alternative),
    ("pro_beta", pro.ready_beta, pro.immature_beta),
    ("pro_gamma", pro.ready_gamma, pro.immature_gamma),
)
loaded = {name: cell.stock(cytosol, "ap1b_cdh1_" + name, U) for name, _, _ in routes}
parts: tuple[Component, ...] = (
    BasolateralAccess(adaptor=coat.adaptor),
    *(coat.PolarizedSorting(donor=source, adaptor=coat.adaptor, lattice=coat.lattice,
                            loaded=loaded[name], exposed=target).named("ap1b_cdh1_" + name)
      for name, source, target in routes),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in loaded.values()}
