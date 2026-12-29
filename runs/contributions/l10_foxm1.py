"""R-HSA-4088024. Select nuclear cyclin B1-CDK1. Compare SKP2
promoter occupancy at equal latent FOXM1 with varying Gravin capture
of mobile PLK1. Count one FOXM1 per state and one PLK1 per bound
intermediate. Two ATP prime, two more complete activation. Track
completed product by extent after mixing with competent FOXM1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l04_rnmt_t77 import pair
from runs.contributions.l04_foxm1 import factor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fzr1 import FzrPhosphorylation, atp_c, adp_c
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.nuclear_inventory import cell, nucleus


class FoxmPriming(FzrPhosphorylation):
    source = (
        "PMID 19160488 two CDK1 marks license PLK1 recruitment. "
        "Assume equivalent order and 1/(U² T) transfer per site "
        "like Gravin. Fixed latent cohort without reversal."
    )


class FoxmDock(EffectorBinding):
    source = (
        "PMID 19160488. Assume rapid nuclear access to mobile "
        "PLK1 and borrow Gravin 1/(U T) capture and 2 T dwell."
    )


class FoxmCompletion(Component):
    source = (
        "PMID 19160488 PLK1 activation of FOXM1. Assume two rapid "
        "successive transfers per productive encounter, first ATP "
        "limiting at 1/(U T). Treat product as competent also at "
        "the SKP2 promoter (target PMC1316960)."
    )
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=transfer * bound * atp,
                   per_cycle=[move(1, bound, product), form(1, kinase), move(2, atp, adp)],
                   publish_extent=True)


latent, first, second, bound = states = tuple(cell.stock(nucleus, name, U) for name in (
    "latent_foxm1", "foxm1_one_cdk_mark", "foxm1_two_cdk_marks", "foxm1_primed_plk1",
))
parts: tuple[Component, ...] = (
    *(FoxmPriming(kinase=pair, target=before, modified=after, available=n,
                  atp=atp_c, adp=adp_c).named(f"foxm1_cdk1_{3-n}")
      for before, after, n in ((latent, first, 2), (first, second, 1))),
    FoxmDock(site=second, free=plk1, bound=bound),
    Access(pool=bound).named("foxm1_plk1_access"),
    FoxmCompletion(bound=bound, kinase=plk1, product=factor, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
