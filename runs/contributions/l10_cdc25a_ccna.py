"""R-HSA-170158. CDC25A returns Tyr15-inhibited cyclin A2-CDK1 to activity.

Supply WEE1 with nuclear cyclin A2-CDK1 and compare the active kinase
left for FZR1, HJURP, MIS18BP1, Treslin and WEE1 priming as CDC25A
varies. WEE1 inhibits the pair and CDC25A restores it. Cyclin A2-CDK1
also primes WEE1 for disposal in l10_ccna_wee1, so the pair and WEE1
oppose each other, and CDC25A decides which holds. CDC25A is shared
with the cyclin E-CDK2 reset in l05_cdc25a. One full pass converts one
ATP to ADP and phosphate. Both enzymes are retained. The inhibited form
keeps one cyclin and one CDK1, stays nuclear and is not exported.
Without WEE1 no inhibited form is made. Implemented and parse-checked
only. Not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdc25a import G1Reset, active as cdc25a
from runs.contributions.l06_wee1 import active as wee1, adp_c, atp_c, phosphate_c
from runs.contributions.l06_wee1_turnover import RetainedActivity, double, primed
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ccna_export import nuclear as ccna_cdk1
from runs.nuclear_inventory import cell, nucleus


class CyclinAReset(G1Reset):
    source = (
        "Reactome R-HSA-170158, P30304 with P20248 and P06493. "
        "Timofeev et al. 2009 FEBS Lett 583:841 (PMID 19192479), human "
        "cancer cell lines: CDC25A activates Cdk1-2/cyclin A as well "
        "as Cdk1/cyclin B, acts before CDC25B, and its repression "
        "lowers cyclin A-associated kinase activity. No rate is given. "
        "Borrowed: the l05_cdc25a unit hazards, 1/(U² T) WEE1 transfer "
        "at unit ATP and 1/(U T) CDC25A removal. "
        "Assumed: only Tyr15 is resolved, WEE1 is the kinase that "
        "makes the inhibited form, and Thr161 phosphate is kept "
        "throughout. Water is buffered."
    )


class RetainedOnCyclinA(RetainedActivity):
    source = (
        "As in l06_wee1_turnover (PMC3510014), CDK1-marked WEE1 keeps "
        "its catalytic activity until captured. Applied to the cyclin "
        "A2-CDK1 substrate at the same unit rate."
    )


inhibited = cell.stock(nucleus, "ccna2_cdk1_py15", U)
parts: tuple[Component, ...] = (
    CyclinAReset(active=cdc25a, inhibited=inhibited, wee1=wee1, pair=ccna_cdk1,
                 atp=atp_c, adp=adp_c, pi=phosphate_c).named("l10_cdc25a_wee1_ccna2_cdk1"),
    *(RetainedOnCyclinA(enzyme=state, competent=ccna_cdk1, inhibited=inhibited, donor=atp_c,
                        spent=adp_c).named(f"l10_wee1_p{i}_ccna2_cdk1")
      for i, state in enumerate((primed, double), 1)),
    # The policy for the active nuclear pair is in l11_ccna_export.
    Access(pool=inhibited).named("l10_ccna2_cdk1_py15_access"),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
