"""R-HSA-170076. CAK phosphorylates Thr161 of cyclin B1-bound CDK1.

Supply a pulse of assembled, unphosphorylated cyclin B1-CDK1 and compare
the active mitotic kinase that l06_ireb2 offers its many substrates as
free CAK varies. Only the Thr161-phosphorylated pair joins that active
pool. CAK is shared with the cyclin A2 route in l10_cak_cdk1_ccna, CDK4
and CDK2 priming and the TFIIH partition. Each activation uses one ATP
and retains CAK. Each pre-activation unit holds one cyclin B1 and one
CDK1, and both return to their free pools if the pair separates first.

The direct pairing in l06_ireb2 assumes rapid activation on assembly
and so still lumps this step for the subunits it pairs itself.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_cdk4_release import cak
from runs.contributions.l06_ireb2 import cdk, pair as active
from runs.contributions.l09_fzr1 import cyclin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cak_cdk1_ccna import TLoopCommitment
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class CyclinBCommitment(TLoopCommitment):
    source = (
        "Reactome R-HSA-170076, P06493 with P14635 and the CDK7, cyclin "
        "H, MAT1 trimer. Desai et al. 1995 (PMID 7799941), purified "
        "human proteins: CDC2-cyclin B forms with high affinity without "
        "phosphorylation, unlike CDC2-cyclin A. Merrick et al. 2008 "
        "(PMID 19061641): on Cdk7 inhibition in human cells cyclin B is "
        "diverted from Cdk1 to Cdk2, so the stable pair still depends "
        "on CAK in vivo. "
        "Borrowed: the l02_cdk4_release CAK law, 1/(U² T). "
        "Assumed: the usual 0.5/T escape for the unphosphorylated "
        "pair, a quarter of the cyclin A2 value, to carry the higher "
        "affinity. Nuclear CAK reaches the shuttling pair and export of "
        "the product is rapid, so it is delivered to the cytosolic "
        "active pool. Thr14 and Tyr15 control stays with l06_wee1 and "
        "l11_pkmyt1."
    )


pre = cell.stock(nucleus, "ccnb1_cdk1_pre_t161", U)
parts: tuple[Component, ...] = (
    CyclinBCommitment(pre=pre, cak=cak, atp=atp_c, adp=adp_c, ready=active,
                      cyclin=cyclin, kinase=cdk, off=0.5 / T).named("l10_cak_ccnb1_cdk1_t161"),
    Access(pool=pre).named("l10_ccnb1_cdk1_pre_t161_access"),
    synthesis(pre, 0 * U / T, source="Optional G2 pulse of assembled unphosphorylated pairs."),
)
start: dict[Stock, Quantity] = {pre: 0 * U}
