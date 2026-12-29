"""MAPK-marked ELK1 joins the loaded EGR1 promoter and raises its output.

Reactome R-HSA-9612073 (release 99): NGF- and MAPK-dependent EGR1,
EGR2 and EGR4 expression, with ELK1 and SRF named as regulators.
Event references, titles checked and used for direction:
- Schwachtgen et al. 2000 (DNA Seq 10:429, PMID 10826704): the full
  promoter sequence of human EGR1, demonstrating a fifth functional
  serum response element, so the human promoter carries several.
- Mullenbrock et al. 2011 (J Biol Chem 286:45131, PMID 22065583):
  a preferentially NGF-induced transcriptional programme regulated
  by sustained MAPK/ERK signalling.
- Bahrami and Drablos 2016 (Adv Biol Regul 62:37, PMID 27220739) on
  immediate-early response gene regulation, and Pagel and Deindl
  2011 (Indian J Biochem Biophys 48:226, PMID 22053691) on EGR1 in
  signal transduction cascades.
None gives a rate, an occupancy or a fold change for this element.

What was missing. l04_egr1_sre loads the EGR1 promoter with
S133-phosphorylated CREB1 and S103-phosphorylated SRF and gives that
state twice the basal weight. SRF at a serum response element works
with a ternary complex factor, and this cell has one: ELK1 with the
S383 mark that ERK2 writes and a phosphatase removes (l07_elk1),
which until now reached only the FOS promoter. The MAPK arm of this
event is that factor, so it is added at the EGR1 serum response
element too.

Reused stocks. The loaded promoter is the state of l04_egr1_sre and
pS383-ELK1 is the pool of l07_elk1, whose one policy is there and
covers this draw as well. The product is the nuclear EGR1 RNA of
l04_adarb2 that the loaded state already writes.

Model. One pS383-ELK1 joins one loaded promoter, with the
open-chromatin gate, and both return on release. The ternary state
writes the same EGR1 RNA at four times the basal share, twice what
the loaded state alone gives. A promoter copy is in one state at a
time, so this is a raised output for the copies ELK1 occupies, not
an extra output for the same copy.

What limits, and what follows. ERK2 limits first: without the mark
there is no ternary factor, which is the MAPK dependence the event
names. Then the loaded promoter limits, since it needs both
phospho-CREB1 and phospho-SRF. Each ternary promoter is one
pS383-ELK1 withheld from the FOS promoter of l07_fos_sumo, so EGR1
and FOS compete for the same factor, and one loaded EGR1 promoter
that cannot unload until ELK1 leaves, holding its CREB1 and SRF with
it. Downstream, more EGR1 RNA means more EGR1 protein for its own
autoregulation, for NAB1 masking and for the CDK5R1, TF, TPH1, TRIB1
and VGF promoters it drives. Sum the vacant, loaded and ternary
states for the promoter.

Assumed. One ELK1 per loaded promoter, the open-dependent 1/(U T)
encounter and 2 T residence used at the FOS promoter, and a fourfold
basal weight: the direction is measured, the ratio is not. EGR2 and
EGR4 are not given this input. EGR2 has a message only under POU3F1
in l04_pou3f1, with no serum response element, and EGR4 has no stock
at all; both are unknown here, not zero. SRF is not re-bound: the
ternary factor joins the promoter that already holds it.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_adarb2 import targets
from runs.contributions.l04_egr1_sre import loaded
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_elk1 import marked
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TernaryFactorBinding(PromoterBinding):
    source = (
        "R-HSA-9612073 names ELK1 and SRF, and PMID 10826704 the serum "
        "response elements of the human promoter. One pS383-ELK1 per loaded "
        "promoter. Borrow the open-dependent 1/(U T) encounter and 2 T "
        "residence that l07_elk1 uses at the FOS promoter. No measured "
        "affinity."
    )


class TernaryOutput(Component):
    source = (
        "PMIDs 22065583 and 27220739, direction only: EGR1 induction "
        "follows sustained MAPK signalling at these elements. "
        "Assume four times the basal share, twice the loaded state's "
        "weight in l04_egr1_sre. The ratio is assumed."
    )
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    gain = parameter(4, nonnegative=True)
    produce = flow(
        source=external("implicit_nucleotides"), target=rna,
        rate=gain * ac.elongation.turnover * productive * ac.recruitable.of(bound, opened, closed)
        / (actb + aldh2 + 1 * U), publish_total=True,
    )


ternary = cell.stock(nucleus, "egr1_gene_pcreb1_psrf_elk1_ps383", U)
# pS383-ELK1 keeps its one policy in l07_elk1. The loaded promoter
# gains a second draw here, so its one policy is added in its owner's
# file, l04_egr1_sre. The ternary state is drawn only by its release.
parts: tuple[Component, ...] = (
    TernaryFactorBinding(free=marked, vacant=loaded, bound=ternary, opened=ac.opened,
                         closed=ac.closed).named("l04_egr1_elk1_binding"),
    TernaryOutput(bound=ternary, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                  actb=tx.actb_available, aldh2=tx.aldh2_available,
                  rna=targets["egr1"][0]).named("l04_egr1_elk1_output"),
)
start: dict[Stock, Quantity] = {ternary: 0 * U}
