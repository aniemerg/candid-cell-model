"""At matched cyclin E1 and E2 supplies vary CDKN3 and follow
RB release. Count free competent CDK2 as Thr160-phosphorylated
on delivery, consistent with immediate activity on cyclin binding.
One full reset and reactivation converts ATP to ADP and phosphate.
Include the unprimed monomer and both cyclin complexes in CDK2 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_cdk4_release import cak
from runs.contributions.l04_cdk2 import cdk2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MonomerReset(Component):
    source = (
        "Q16667 PMID 7569954, KAP dephosphorylates Thr160 on free "
        "CDK2. Exclude cyclin-bound CDK2 and generic tyrosine activity. "
        "PMID 19061641 supports CDK7 priming before assembly in human "
        "cells. Assume rapid perinuclear monomer exchange, no productive "
        "capture before priming, buffered water and rapid Pi exchange. "
        "Borrow CDK4 CAK rate and match reset at unit inputs."
    )
    enzyme: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = cycle(rate=hydrolysis * enzyme * primed,
                  per_cycle=[move(1, primed, plain), form(1, pi)], publish_extent=True)
    prime = cycle(rate=transfer * kinase * plain * atp,
                  per_cycle=[move(1, plain, primed), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "perinuclear_cdkn3", U)
plain = cell.stock(nucleus, "unprimed_cdk2", U)
parts: tuple[Component, ...] = (
    MonomerReset(enzyme=active, kinase=cak, primed=cdk2, plain=plain, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=plain).named("unprimed_cdk2_access"),
    synthesis(active, 0 * U / T, source="Optional active KAP input."),
    degradation(active, 0.1 / T, source="Borrow free CAK lifetime."),
    degradation(plain, 0.1 / T, source="Retain 10 T free CDK2 lifetime after reset."),
)
start: dict[Stock, Quantity] = {active: 0 * U, plain: 0 * U}
