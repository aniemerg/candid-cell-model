"""MDM4 joins the MDM2:p53 pair, holds p53 longer and speeds its first tag.

Complex Portal CPX-6093 (ECO:0005547, inferred): MDM4 O15151, TP53
P04637 and MDM2 Q00987, copy numbers unresolved. PMID 14507994
(cultured cells and in vitro assays): HdmX stimulates Hdm2-mediated
ubiquitination and degradation of p53. PMID 30689920 and PMID
14707283 review the MDM2:MDM4 RING heterodimer and the masking of
the p53 transactivation domain by both proteins. No rate is taken
from them.

l05_fam193a notes that the cell had no p53 repression by MDM4. Add
it on the pair of l09_mdm2_p53_mask. One mobile MDM4 of l09_usp2
joins one MDM2:p53 pair, reversibly. While it stays the pair cannot
come apart, so p53 is held off its promoters longer. The three-part
complex also takes one nuclear donor package and becomes the primed
p53 of l09_ube4b, releasing MDM4. That is the MDM4-dependent
increment in priming. The lumped priming of free pools in l09_ube4b
is unchanged. MDM4 is a cytosolic stock. Its entry with MDM2 and its
return on release are lumped into the binding steps, an assumption.

Which limits: by default MDM4, an optional cohort that is zero.
With MDM4 supplied, the MDM2:p53 pair limits, and behind it nuclear
MDM2. MDM4 is also drawn by MDM2 tagging in the cytosol and by
FAM193A, so both lower what reaches p53. The shared substrate is
the p53 set. Follow primed and UBE4B-extended p53 to the nuclear
proteasome, and SFN and CDKN1A promoter occupancy. Nuclear donor
packages are shared with every nuclear ligase. Silent without MDM4
and a p53 input.

Compare processed p53 and promoter occupancy at equal p53 and MDM2
across MDM4 and FAM193A. Count one MDM4, one MDM2 and one p53 set in
the complex. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_mdm2_p53_mask import masked
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube4b import primed
from runs.contributions.l09_usp2 import client as mdm4
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class HeterodimerJoining(InhibitorBinding):
    source = (
        "CPX-6093, PMID 30689920. Assumed 1/(U T) encounter and 2 T "
        "residence, the values of the borrowed binding law. One "
        "MDM4 per MDM2:p53 pair."
    )


class StimulatedPriming(Component):
    source = (
        "PMID 14507994, direction only. Assumed 1/(U T) transfer at "
        "unit nuclear donor, one package per p53 set as in "
        "l09_ube4b. MDM4 leaves at transfer and MDM2 stays with the "
        "primed set until UBE4B extends it."
    )
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=transfer * complexed * donor,
                  per_cycle=[spend(1, complexed), spend(1, donor), form(1, primed), form(1, partner)],
                  publish_extent=True)


ternary = cell.stock(nucleus, "mdm4_mdm2_masked_p53_sets", U)
parts: tuple[Component, ...] = (
    HeterodimerJoining(inhibitor=masked, partner=mdm4, bound=ternary).named("l09_mdm4_joins_mdm2_p53"),
    StimulatedPriming(complexed=ternary, donor=nuclear_donor, primed=primed,
                      partner=mdm4).named("l09_mdm4_stimulated_p53_priming"),
    Access(pool=ternary).named("l09_mdm4_mdm2_p53_access"),
)
# Mobile MDM4 keeps the policy in l09_usp2 and the pair the one in l09_mdm2_p53_mask.
start: dict[Stock, Quantity] = {ternary: 0 * U}
