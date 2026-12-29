"""R-HSA-2468293. The same CDK1 mark on sororin, on the arm rings.

The arm counterpart of l10_cdca5_cdk1. The kinase is the same mitotic
cyclin B1-CDK1 pair and the chemistry is the same; what differs is the
ring population and its fate. ESCO1 builds the arm rings in l04_esco1 on
a PDS5-associated SMC1A:SMC3:RAD21:STAG2 set and leaves the
arm-ring-with-sororin state as a sink, exactly as l04_esco2 does for the
centromeric one.

What distinguishes the marked form, and why the arm event is separate
from the centromeric one: at arms there is no SGO1-PP2A standing over the
ring, so nothing opposes the mark locally. The marked arm ring gives up
its sororin to PLK1 and drops back to the doubly-acetylated PDS5 state
that ESCO1 capture can refill, which is the resolution of arm cohesion
Zhang et al. describe. The centromeric module protects its rings through
the SGO1-PP2A cohort of l01_sgo1; this one has no such step.

The sororin itself is one species once free, so the released arm sororin
joins the same phosphorylated pool the centromeric route fills, and the
single dephosphorylation that recycles it stays with its one owner in
l10_cdca5_cdk1. Arms and centromeres therefore compete for the available
sororin that returns, through the policy l04_esco1 already holds on it.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l04_esco1 import double, held
from runs.contributions.l04_rnmt_t77 import pair as cdk1
from runs.contributions.l10_cdca5_cdk1 import released
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus


class ArmSororinRelease(Component):
    source = (
        "Measured: Reactome R-HSA-2468293, 'CDK1 phosphorylates CDCA5 "
        "(Sororin) at chromosomal arms', in Resolution of Sister Chromatid "
        "Cohesion, with CCNB1 (P14635) and CCNB2 (O95067) as the catalyst "
        "group, the same pair as the centromeric event; this cell has one "
        "such pool, the nuclear mitotic CCNB1-CDK1 of l04_rnmt_t77. Dreier "
        "et al. 2011 J Cell Sci 124:2976 (PMID 21878504) is the event's "
        "reference for Cdk1-mediated phosphorylation of sororin, and Zhang "
        "et al. 2011 J Biol Chem 286:41826 (PMID 21987589) show that "
        "sororin's interaction with PLK1 mediates resolution of chromosomal "
        "arm cohesion, which is the arm-specific point and the reason "
        "release here is PLK1 dependent. "
        "Borrowed: the arm ring states from l04_esco1, the kinase and the "
        "optional PLK1 cohort of l01_gravin, the free phosphorylated "
        "sororin pool and all three rate constants from l10_cdca5_cdk1, so "
        "the arm and centromeric marks differ only in the ring they act on "
        "and can be compared directly. The dephosphorylation that returns "
        "that sororin to the available pool is not repeated here: it has "
        "one owner, in l10_cdca5_cdk1, and serves both routes. "
        "Assumed: as in the centromeric module, that the marked ring "
        "releases its sororin only with PLK1, and that one phosphate is "
        "counted for the CDK1 mark and one for the PLK1 step, both carried "
        "off on the released sororin. Site assignments are not transferred. "
        "Also assumed: that PDS5 stays with the arm ring through the mark "
        "and the release, as l04_esco1 keeps it through acetylation, so no "
        "PDS5 is returned to its free pool here. WAPL, which would act on "
        "the ring once sororin has gone, is not in this cell, so the "
        "unretained arm ring is left where ESCO1 capture can refill it "
        "rather than being opened. Both kinases are retained."
    )
    kinase: Stock = reads_amount(U)
    polo: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * retained * atp,
        per_cycle=[move(1, retained, marked), move(1, atp, adp)], publish_extent=True,
    )
    resolve = cycle(
        rate=assisted * polo * marked * atp,
        per_cycle=[move(1, marked, ring), form(1, released), move(1, atp, adp)],
        publish_extent=True,
    )


marked = cell.stock(nucleus, "arm_smc3_pds5_two_ac_sororin_ps", U)
# The one new state has a single draw, the release below it. The arm ring with
# sororin had no consumer at all before this route. The free phosphorylated
# sororin is filled here and by l10_cdca5_cdk1 and drawn only by the single
# dephosphorylation there, so it needs no policy; the available sororin both
# routes ultimately refill keeps its one policy in l04_esco1, and cytosolic ATP
# keeps its own in l10_exchange.
parts: tuple[Component, ...] = (
    ArmSororinRelease(kinase=cdk1, polo=plk1, ring=double, retained=held, marked=marked,
                      released=released, atp=atp_c,
                      adp=adp_c).named("l10_cdca5_arm_mark"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
