"""TNRC6A binds miR-26-loaded AGO2 in the cytosol.

Reactome R-HSA-5578965 (release 99, cytosol): TNRC6A + AGO2:miRNA
-> TNRC6A:AGO2:miRNA. Takimoto et al. 2009 (RNA 15:1078, PMID
19398495): mammalian GW182 has multiple Argonaute-binding sites and
acts in miRNA-mediated translational repression. Lazzaretti et al.
2009 (RNA 15:1059, PMID 19383768): the C-terminal domains of
TNRC6A, B and C silence a bound transcript on their own. Landthaler
et al. 2008 (RNA 14:2580, PMID 18978028): TNRC6 proteins are part of
human Argonaute complexes with their targets. No affinity,
occupancy or rate is taken from these.

Already present. l04_limd1 owns cytosolic TNRC6A (an optional input,
zero by default) and lets it join only the LIMD1-bridged,
S387-phosphorylated AGO2:miR-132 on MECP2 message. TNRC6C routes
exist for other guides. The direct GW contact with loaded AGO2 was
missing.

Model. TNRC6A pairs reversibly with the miR-26-loaded AGO2 of
l05_ago2, the same cargo IPO8 takes in l04_ipo8_ago2. The
TNRC6A-bound complex is effector-complete and inactivates CDC6
message (l04_cdc6) through the existing inactive state.

What limits. TNRC6A is the scarce partner whenever it is supplied
at all. It now divides between miR-26 complexes and the LIMD1 route,
so a larger miR-26 cohort leaves less TNRC6A to silence MECP2
message, and LIMD1 demand lowers CDC6 silencing. Loaded AGO2 is
shared with IPO8 pairing, guide turnover and the l06_vapa family
captures. Sum tnrc6a_ago2_mir26 into TNRC6A, AGO2 and guide totals.

Assumed. One TNRC6A per loaded AGO2 although several GW sites
exist, with the 1/(U T) contact and 1 T residence l04_limd1 uses
for its TNRC6A step. The 0.5/(U T) silencing weight, twice the
unresolved loaded-AGO2 term of l05_ago2 and equal to the IPO8-paired
weight, is a direction only. Deadenylase recruitment and message
decay stay inside the existing inactive-message route. TNRC6B has
no stock here: unknown, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_cdc6 import inactive, message
from runs.contributions.l04_ipo8_ago2 import RecruitedSilencing
from runs.contributions.l04_limd1 import tnrc6a
from runs.contributions.l05_ago2 import loaded
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.expression_inventory import cytosol


class EffectorSilencing(RecruitedSilencing):
    source = (
        "PMIDs 19398495 and 19383768: GW182 proteins bind Argonaute "
        "and silence the bound transcript. Assume 0.5/(U T), twice "
        "the unresolved loaded-AGO2 term of l05_ago2. Ratio assumed."
    )


bound = cell.stock(cytosol, "tnrc6a_ago2_mir26", U)
parts: tuple[Component, ...] = (
    # R-HSA-5578965; PMID 19398495. Borrow the l04_limd1 TNRC6A step:
    # 1/(U T) encounter and 1 T residence. No measured affinity.
    CapPartner(cap=loaded, partner=tnrc6a, occupied=bound, association=1 / (U * T),
               dissociation=1 / T).named("l04_tnrc6a_ago2_mir26_pairing"),
    EffectorSilencing(pair=bound, message=message,
                      inactive=inactive).named("l04_tnrc6a_cdc6_silencing"),
    # Pair release here and nuclear import (l04_tnrc6a_import) both draw
    # the complex, so its one policy sits here with the owner.
    Access(pool=bound).named("l04_tnrc6a_ago2_mir26_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
