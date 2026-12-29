"""R-HSA-170087. CAK commits cyclin A2-bound CDK1 by Thr161 phosphorylation.

Supply a nuclear pulse of weakly paired, unphosphorylated cyclin A2-CDK1
and compare how much becomes the exportable active kinase of
l11_ccna_export as free CAK varies. CAK is shared with CDK4 Thr172
priming, CDK2 priming and the TFIIH partition, so those draws now decide
whether the pair is committed or falls apart. A pair that falls apart
returns cyclin A2 to the pool CDK2 also binds and CDK1 to its free pool.
Each activation uses one ATP. CAK is the catalyst and is retained. Each
pre-activation unit holds one cyclin A2 and one CDK1.

The direct cytosolic pairing in l01_fmnl2 makes active kinase at once
and so still lumps this step. It handles re-pairing of the returned
subunits. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fmnl2 import cdk, cyclin
from runs.contributions.l02_cdk4_release import cak
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_ccna_export import nuclear as ready
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class TLoopCommitment(Component):
    source = (
        "Reactome R-HSA-170087, P06493 with P20248 and the P50613, "
        "P51946, P51948 trimer. Desai et al. 1995 Mol Cell Biol 15:345 "
        "(PMID 7799941), purified human proteins: CDC2-cyclin A forms "
        "with high affinity only after CAK phosphorylation of the "
        "activating threonine. Merrick et al. 2008 Mol Cell 32:662 "
        "(PMID 19061641), human cells: cyclin A joins Cdk1 only after "
        "Cdk2 complexes plateau, with Cdk7 acting catalytically. "
        "Neither gives a rate usable here. "
        "Borrowed: the l02_cdk4_release CAK law, 1/(U² T) at unit CAK "
        "and ATP. "
        "Assumed: the unphosphorylated pair falls apart at 2/T, four "
        "times the usual 0.5/T escape, to stand for low affinity. "
        "Rapid exchange of the returned subunits with their cytosolic "
        "pools, no Thr14 or Tyr15 marks, and no phosphatase on Thr161."
    )
    pre: Stock = reads_amount(U)
    cak: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    activate = cycle(
        rate=marking * cak * pre * atp,
        per_cycle=[move(1, pre, ready), move(1, atp, adp)], publish_extent=True,
    )
    fall_apart = cycle(
        rate=off * pre,
        per_cycle=[spend(1, pre), form(1, cyclin), form(1, kinase)], publish_extent=True,
    )


pre = cell.stock(nucleus, "ccna2_cdk1_pre_t161", U)
parts: tuple[Component, ...] = (
    TLoopCommitment(pre=pre, cak=cak, atp=atp_c, adp=adp_c, ready=ready,
                    cyclin=cyclin, kinase=cdk).named("l10_cak_ccna2_cdk1_t161"),
    Access(pool=pre).named("l10_ccna2_cdk1_pre_t161_access"),
    synthesis(pre, 0 * U / T, source="Optional S and G2 pulse of weakly paired subunits. Pairing itself is not resolved."),
)
start: dict[Stock, Quantity] = {pre: 0 * U}
