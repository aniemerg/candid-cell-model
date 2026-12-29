"""UHRF1 reads hemimethylated CpG and presents it to DNMT1.

Reactome R-HSA-5334099 (release 99, nucleoplasm): UHRF1 binds
chromatin with hemimethylated cytosine. Measured context:
- Qian et al. 2008 (J Biol Chem 283:34490, PMID 18945682): the
  structure of the human UHRF1 SRA domain and its binding of
  hemimethylated CpG.
- Bostick et al. 2007 (Science 317:1760, PMID 17673620): UHRF1 is
  required to maintain DNA methylation in mammalian cells.
- Rothbart et al. 2012 (Nat Struct Mol Biol 19:1155, PMID 23022729):
  the association of UHRF1 with methylated H3K9 directs the
  maintenance of DNA methylation. Rothbart et al. 2013 (Genes Dev
  27:1288, PMID 23752590): multivalent engagement by the linked
  tandem Tudor and PHD domains is required for the epigenetic
  inheritance of DNA methylation.
None of these abstracts gives a rate, an affinity or an occupancy.

What was missing. l09_uhrf1 has active UHRF1 only as a free nuclear
ligase that ubiquitinates H3 K18 and K23, and l07_dnmt1 has the
recruited DNMT1 on that doubly ubiquitinated tail methylating
hemimethylated dyads straight from the pool. Neither has UHRF1
reading the hemimethylated DNA itself, which is the step that makes
the enzyme a maintenance factor rather than a histone ligase.

Model. One active UHRF1 (l09_uhrf1) takes one hemimethylated dyad
(l07_dnmt1) into a read state through its SRA domain, and both
return on release. The rate is scaled by the H3K9me3 fraction of
l07_setdb2, which is read and not spent, since the Tudor and PHD
engagement of that mark is required for maintenance. DNMT1 on the
dual-ubiquitinated tail then methylates the read dyad, consuming one
SAM for one SAH, giving a maintained dyad and returning UHRF1. DNMT1
is retained, as in l07_dnmt1.

What the changed form distinguishes. The read state is the only
hemimethylated form that carries a presenting factor. It competes
for dyads with the direct maintenance route of l07_dnmt1, so a rise
in UHRF1 shifts maintenance onto the presented path rather than
adding to it, and every UHRF1 bound to DNA is one withdrawn from H3
K18 and K23 ubiquitination in l09_ube2d1. That lowers the dual
ubiquitinated tails and with them recruited DNMT1, so the enzyme
limits its own recruiting mark while it reads DNA. Through the
H3K9me3 term, SETDB2 activity now reaches DNA methylation
maintenance: without that mark the presented route is silent and
only the direct route runs. The product joins the maintained dyads
that MeCP2, MBD2, MBD3L1 occupancy and TET2 oxidation read. Count
each read dyad once in dyad and UHRF1 totals.

Assumed. One UHRF1 per dyad, with the 1/(U T) association and 2 T
residence l09_uhrf1 borrows from l09_phf20l1, and an assumed 1 U
half response for the H3K9me3 requirement, which is measured as
required but not as a dependence. Catalysis keeps the 0.3/(U² T)
coefficient of l07_dnmt1, so the presented route is not given a
faster turnover: the benefit is presentation, not a changed kcat.
Base flipping, the ubiquitin-dependent and RFTS-dependent steps and
the order of DNA and histone reading are not separated. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_kmt2a as donor, l09_uhrf1 as ligase
from runs.contributions.l07_dnmt1 import full, hemi
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb2 import me3
from runs.nuclear_inventory import cell, nucleus


class HemimethylatedReading(Component):
    source = (
        "R-HSA-5334099; PMID 18945682 for SRA binding of hemimethylated "
        "CpG and PMIDs 23022729 and 23752590 for the required H3K9me3 "
        "engagement. One UHRF1 per dyad. Borrow the 1/(U T) association "
        "and 2 T residence of l09_uhrf1, with the rate scaled by the "
        "H3K9me3 fraction over an assumed 1 U half response. The mark "
        "is read, not consumed. No affinity is measured."
    )
    reader: Stock = reads_amount(U)
    dyad: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mark: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=binding * reader * dyad * mark / (half + mark),
        per_cycle=[spend(1, reader), move(1, dyad, bound)], publish_extent=True,
    )
    detach = cycle(rate=release * bound,
                   per_cycle=[form(1, reader), move(1, bound, dyad)])


class PresentedMaintenance(Component):
    source = (
        "PMID 17673620: UHRF1 is required for maintenance methylation. "
        "The DNMT1 recruited on the H3 K18Ub/K23Ub tail of l09_uhrf1 is "
        "the catalyst and is retained. Keep the 0.3/(U² T) coefficient "
        "of l07_dnmt1: one SAM per dyad, and UHRF1 returns free."
    )
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    maintained: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * bound * sam,
        per_cycle=[spend(1, bound), spend(1, sam), form(1, maintained), form(1, sah),
                   form(1, reader)],
        publish_extent=True,
    )


bound = cell.stock(nucleus, "hemimethylated_cpg_uhrf1", U)
# Active UHRF1 gains a second draw here, so its one policy is added in
# its owner's file, l09_uhrf1; the H3 transfers only read it. The
# hemimethylated dyads already have theirs in l07_dnmt1_sumo, which
# covers the two maintenance routes and this reading. Nuclear SAM keeps
# its own in l07_kmt2a and H3K9me3 is only read. Reading and catalysis
# both draw the read state, owned here.
parts: tuple[Component, ...] = (
    HemimethylatedReading(reader=ligase.enzyme, dyad=hemi, bound=bound,
                          mark=me3).named("l04_uhrf1_hemimethylated_reading"),
    PresentedMaintenance(enzyme=ligase.occupied, bound=bound, maintained=full,
                         reader=ligase.enzyme, sam=donor.sam,
                         sah=donor.sah).named("l04_uhrf1_presented_maintenance"),
    RemodelerAccess(pool=bound).named("l04_hemimethylated_cpg_uhrf1_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
