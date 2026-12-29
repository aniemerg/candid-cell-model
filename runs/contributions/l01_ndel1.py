"""Conditional neural progenitor pulse with CDK1-primed NDEL1.
Compare LIS1 available for dynein loading and PAF hydrolase assembly
at fixed primed input and differing p35:CDK5 amounts. Each complex
holds one LIS1 dimer and one NDEL1 binding unit. Only the additional
CDK5 phosphate is charged here, retained after LIS1 release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dcx import kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_pafah import beta_pair
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LisRetention(Component):
    source = (
        "Hebbar et al., J Cell Biol 182:1063, Fig 2. CDK5 S231 signal "
        "and enhanced LIS1 recovery with both CDK1 and CDK5 in vitro. "
        "Assume one limiting CDK5 transfer on preprimed free binding "
        "units and p35 activation as in l01_dcx. Model stronger capture "
        "as a twofold residence increase from 1 T, not a fit to pulldown. "
        "Assume unit association and marking at unit inputs, 2/T shared "
        "access and exclusion from motor loading while complexed."
    )
    enzyme: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    lis: Stock = reads_amount(U)
    weak: Stock = reads_amount(U)
    strong: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(primed, capacity=ceiling * primed, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    slow = parameter(0.5 / T, nonnegative=True)
    finish = cycle(rate=activity * enzyme * primed * atp,
                   per_cycle=[move(1, primed, marked), move(1, atp, adp)], publish_extent=True)
    capture = cycle(rate=bind * lis * primed, per_cycle=[move(1, primed, weak), spend(1, lis)])
    escape = cycle(rate=release * weak, per_cycle=[move(1, weak, primed), form(1, lis)])
    retain = cycle(rate=bind * lis * marked, per_cycle=[move(1, marked, strong), spend(1, lis)])
    detach = cycle(rate=slow * strong, per_cycle=[move(1, strong, marked), form(1, lis)])


primed, marked, weak, strong = (
    cell.stock(cytosol, name, U) for name in (
        "cdk1_primed_ndel1", "cdk1_cdk5_ndel1", "primed_ndel1_lis1", "dual_ndel1_lis1",
    )
)
parts: tuple[Component, ...] = (
    LisRetention(enzyme=kinase, primed=primed, marked=marked, lis=beta_pair,
                 weak=weak, strong=strong, atp=atp_c, adp=adp_c),
    # LIS1 retention here and katanin p60 retention in l12b_ndel1_katna1 both
    # claim the dual-marked state, which carried no allocation policy. Add the
    # one policy here, in the owner's file, at the same 2/T as the primed pool.
    Access(pool=marked).named("dual_marked_ndel1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primed, marked, weak, strong)}
