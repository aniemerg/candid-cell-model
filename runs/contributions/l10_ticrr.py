"""R-HSA-9929719. Cyclin A2-CDK1 primes Treslin for CDC45 loading.

Supply Treslin with loaded MCM and compare assembled CMG and the dCTP
left for DCTPP1 and the dCMP deaminase sensor in l10_cmg as nuclear
cyclin A2-CDK1 varies. Primed Treslin delivers CDC45 and GINS to loaded
MCM. It is not part of the fork and is retained. Each priming uses one
ATP and each reset releases one phosphate. Forks made here are the same
stock as those of l10_cmg, so they draw the same dCTP and ATP.

The lumped activation in l10_cmg stands for firing under unresolved,
permissive S-phase CDK. This route adds the part that follows a tracked
kinase. To make all firing depend on primed Treslin set that
association to zero. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cmg import active as fork, cdc45, gins, mcm
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ccna_export import nuclear as ccna_cdk1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TreslinLicensedFiring(Component):
    source = (
        "Reactome R-HSA-9929719, Q7Z2Z1 with P20248 and P06493. "
        "Pagliuca et al. 2011 Mol Cell 43:406 (PMID 21816347), human "
        "cells: c15orf42/Sld3 (Treslin) is a cyclin A substrate that "
        "links cyclin A to DNA replication. Kumagai et al. 2011 J Cell "
        "Biol 193:995 (PMID 21646402), human cells and Xenopus extract: "
        "Cdk phosphorylation of Treslin Ser1000 is needed for TopBP1 "
        "binding and for replication. Boos et al. 2011 Curr Biol "
        "21:1152 (PMID 21700459): the same dependence in human cells. "
        "Those studies used CDK2. The CDK1 partner follows Reactome. "
        "No rate is given. "
        "Borrowed: the 1/(U² T) kinase transfer at unit ATP and the "
        "l10_cmg 1 T firing wait at unit partners, here also at unit "
        "primed Treslin. "
        "Assumed: one effective site, TopBP1 and MTBP not limiting and "
        "folded into the primed form, a 0.5/T reset by an unresolved "
        "phosphatase, and Treslin released intact after each firing."
    )
    kinase: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    cdc45: Stock = reads_amount(U)
    gins: Stock = reads_amount(U)
    fork: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / (U * U * U * T), nonnegative=True)
    prime = cycle(
        rate=transfer * kinase * idle * atp,
        per_cycle=[move(1, idle, primed), move(1, atp, adp)], publish_extent=True,
    )
    unprime = cycle(rate=reset * primed, per_cycle=[move(1, primed, idle), form(1, pi)])
    fire = cycle(
        rate=delivery * primed * loaded * cdc45 * gins,
        per_cycle=[spend(1, loaded), spend(1, cdc45), spend(1, gins), form(1, fork)],
        publish_extent=True,
    )


idle, primed = (cell.stock(nucleus, key, U) for key in ("free_ticrr", "ticrr_ps1000"))
parts: tuple[Component, ...] = (
    TreslinLicensedFiring(kinase=ccna_cdk1, idle=idle, primed=primed, atp=atp_c, adp=adp_c,
                          pi=phosphate_c, loaded=mcm, cdc45=cdc45, gins=gins,
                          fork=fork).named("l10_ticrr_ccna2_cdk1_firing"),
    Access(pool=idle).named("l10_free_ticrr_access"),
    synthesis(idle, 0 * U / T, source="Optional S-phase Treslin supply. No Translation makes it."),
    degradation(idle, 0.1 / T, source="Assumed 10 T lifetime of unprimed Treslin."),
)
start: dict[Stock, Quantity] = {idle: 0 * U, primed: 0 * U}
