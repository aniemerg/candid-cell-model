"""R-HSA-2468287. CDK1 marks the sororin holding a centromeric cohesin ring.

The enzyme is the mitotic cyclin B1-CDK1 pair this cell already shares,
and the molecular form that changes is the sororin bound to the
doubly-acetylated centromeric SMC3 ring that ESCO2 built in l04_esco2.
That module ends before mitosis and leaves the ring-with-sororin state as
a sink; this is what happens to it next.

The downstream process that distinguishes the marked form: only the
marked ring gives its sororin up. PLK1 acts on the marked ring, the
sororin leaves doubly phosphorylated, and the ring drops back to the
unretained doubly-acetylated state that l04_esco2's capture can fill
again. So the CDK1 mark converts a stable ring into a releasable one
without itself removing anything. The SGO1-PP2A cohort of l01_sgo1 is
what returns the released sororin to the available pool, so the same
cohort that protects centromeric cohesion also recycles its sororin, and
two phosphates reach the shared cytosolic phosphate pool per round.

With no mitotic CDK1 pair nothing is marked, and with no PLK1 cohort the
marked rings accumulate and hold their sororin, so both kinases are
switches here rather than assumed.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l01_sgo1 import primed as sgo1_pp2a
from runs.contributions.l04_esco2 import double, held, sororin
from runs.contributions.l04_rnmt_t77 import pair as cdk1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class SororinMarkAndRelease(Component):
    source = (
        "Measured: Reactome R-HSA-2468287, 'CDK1 phosphorylates CDCA5 "
        "(Sororin) at centromeres', in Resolution of Sister Chromatid "
        "Cohesion, with CCNB1 (P14635) and CCNB2 (O95067) as the catalyst "
        "group, so the cyclin B-CDK1 pair is the kinase; this cell carries "
        "one such pool, the nuclear mitotic CCNB1-CDK1 of l04_rnmt_t77, and "
        "CCNB2 is not separated from it. Dreier et al. 2011 J Cell Sci "
        "124:2976 (PMID 21878504), 'Regulation of sororin by Cdk1-mediated "
        "phosphorylation', is the event's reference for the mark itself. "
        "Zhang et al. 2011 J Biol Chem 286:41826 (PMID 21987589) show that "
        "sororin's interaction with polo-like kinase 1 mediates resolution "
        "of chromosomal arm cohesion, which is why release here is PLK1 "
        "dependent. "
        "Borrowed: the kinase pool and the PLK1 cohort (l01_gravin, "
        "optional and starting empty), the centromeric ring and sororin "
        "states from l04_esco2, the SGO1-PP2A cohort from l01_sgo1, the "
        "1/(U^2 T) transfer scale and the one-ATP-per-mark form from the "
        "SGO1 priming in l01_sgo1, and the shared cytosolic ATP, ADP and "
        "phosphate. "
        "Assumed: that the marked ring releases its sororin only with PLK1. "
        "Zhang et al. establish PLK1 acting through sororin for arm "
        "cohesion; whether the centromeric CDK1 mark alone suffices is not "
        "resolved, so no PLK1-independent release term is written, and one "
        "should be added if evidence requires it. The site assignments in "
        "both papers are not transferred: one phosphate is counted for the "
        "CDK1 mark and one for the PLK1 step, both carried off on the "
        "released sororin and both returned to the phosphate pool together "
        "by the phosphatase, which is a lumped removal rather than two "
        "resolved steps. The 1/(U T) dephosphorylation is assumed at the "
        "same scale as the SGO1 capture in l01_sgo1. Both kinases and the "
        "phosphatase are retained; one ring and one sororin are counted "
        "once through every state."
    )
    kinase: Stock = reads_amount(U)
    polo: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    dephosphorylate = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * retained * atp,
        per_cycle=[move(1, retained, marked), move(1, atp, adp)], publish_extent=True,
    )
    resolve = cycle(
        rate=assisted * polo * marked * atp,
        per_cycle=[move(1, marked, ring), form(1, released), move(1, atp, adp)],
        publish_extent=True,
    )
    restore = cycle(
        rate=dephosphorylate * phosphatase * released,
        per_cycle=[move(1, released, available), form(2, phosphate)], publish_extent=True,
    )


marked = cell.stock(nucleus, "centromeric_smc3_two_ac_sororin_ps", U)
released = cell.stock(nucleus, "sororin_cdk1_plk1_phosphorylated", U)
# Both new states have a single draw, the next step of this one route, so
# neither needs an allocation policy. The pools read from elsewhere have one
# each where they are contested: available sororin in l04_esco1 and cytosolic
# ATP in l10_exchange. The ring-with-sororin state of l04_esco2 was a sink
# with no consumer; this route is its first and only one.
parts: tuple[Component, ...] = (
    SororinMarkAndRelease(kinase=cdk1, polo=plk1, phosphatase=sgo1_pp2a, ring=double,
                          retained=held, marked=marked, released=released, available=sororin,
                          atp=atp_c, adp=adp_c,
                          phosphate=phosphate_c).named("l10_cdca5_centromeric_mark"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, released: 0 * U}
