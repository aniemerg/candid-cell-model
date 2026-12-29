"""CORUM 6153, PMID 17038425. Both alpha2-beta2-gamma1 and
alpha2-beta2-gamma3 detected in human skeletal muscle. Resolve
competition during formation before the activity pulse. No rapid
gamma switching inferred from activity changes. PMID 26542978
motivates excluding gamma1-like AMP enhancement from gamma3 priming.

Replace matched preassembled inputs with free chains. At fixed
alpha2 and beta2 vary gamma3 versus gamma1. Compare ACC2 inhibition
and eEF2K marking. Each new trimer retains one of each chain into
all downstream states, including intact sequestration until loss.
Activated gamma3 retains a phosphate in that accounting. Liver
counts do not determine muscle supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_prkaa2_acc2 import active
from runs.contributions.l05_gamma1 import latent, upstream, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleTrimer(Component):
    source = (
        "Assume cooperative 1:1:1 assembly with a 1 T unit encounter "
        "matching gamma1 priming for both isoforms. No exchange or "
        "replacement of the finite precursor pulse."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=assembly * alpha * beta * gamma, publish_extent=True,
                 per_cycle=[spend(1, alpha), spend(1, beta), spend(1, gamma), form(1, trimer)])


class GammaThreePriming(Component):
    source = (
        "Transfer LKB1–STRAD–MO25 basal 1/(U² T) priming from "
        "l05_gamma1 to one activation-loop site. Precursor is "
        "distinct from the refractory post-activity pool."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=rate * kinase * substrate * atp,
                  per_cycle=[move(1, substrate, activated), move(1, atp, adp)], publish_extent=True)


alpha, beta, one, three, ready = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_prkaa2", "free_prkab2", "free_prkag1", "free_prkag3", "unprimed_ampk_a2b2g3",
))
parts: tuple[Component, ...] = (
    MuscleTrimer(alpha=alpha, beta=beta, gamma=one, trimer=latent).named("form_a2b2g1"),
    MuscleTrimer(alpha=alpha, beta=beta, gamma=three, trimer=ready).named("form_a2b2g3"),
    Access(pool=alpha).named("prkaa2_access"),
    Access(pool=beta).named("prkab2_access"),
    # Policy added with the stock, in its declaring file: form_a2b2g1 above and
    # the O-GlcNAc writer in l11b_prkag1_oglcnac both spend free PRKAG1.
    Access(pool=one).named("prkag1_access"),
    GammaThreePriming(kinase=upstream, substrate=ready, activated=active, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
