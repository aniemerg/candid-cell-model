"""R-HSA-1912396. HIF1A joins the NOTCH1 coactivator complex on HES1.

Gustafsson 2005 (PMID 16256737, stem and precursor cell
populations) reports that the Notch intracellular domain interacts
with HIF-1alpha, that under hypoxia HIF-1alpha is recruited to
Notch-responsive promoters upon Notch activation, and that hypoxia
activates those promoters and raises direct Notch target genes,
blocking differentiation in a Notch-dependent way. No affinity,
occupancy or fold is given.

Place the contact where the source observes it. One available
nuclear HIF1A of l07_hif1an docks on a HES1 promoter that already
holds the NICD1:RBPJ:MAML1 ternary (l04_hes1_maml1). The ternary
cannot leave while HIF1A is docked, and the docked promoter keeps
the same twofold templating weight. So HIF1A raises HES1 RNA by
lengthening occupancy, not by a new weight, and only where Notch
is already active. HES1 RNA follows its existing export,
translation and self-repression.

HIF1A is the partner that limits by default: it is an optional
pulse standing for hypoxia, absent otherwise. Each docked promoter
withholds one HIF1A from FIH hydroxylation and from p300, and holds
one ternary away from the NOTCH3 promoter and from RUNX3 capture
for the longer residence.

Assumed. A free NICD1 and HIF1A pair in solution is not tracked.
Holding free NICD1 there would lower ternary assembly, against the
reported direction, and the source does not require it. Only
unhydroxylated HIF1A docks. The 1/(U T) capture and 2 T residence
are the usual borrowed contact scale. Other Notch-responsive
promoters and the MAML2 and MAML3 ternaries are not given this
contact and are unknown, not zero. Any change in NICD1 stability
is not assigned.

Conditional on released NICD1, MAML1 and a HIF1A pulse. At matched
ternary compare HES1 RNA and hydroxylated HIF1A with and without
HIF1A. Count one HIF1A, one ternary and one promoter per docked
state. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_hes1_maml1 as notch, l04_hes5 as hes, transcription as tx
from runs.contributions.l07_hif1an import alpha
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class HypoxicDock(NucleosomeContact):
    source = (
        "PMID 16256737. One HIF1A per ternary-bound HES1 promoter. "
        "Assume 1/(U T) capture and 2 T residence. Release returns "
        "HIF1A and the ternary-bound promoter intact."
    )


class DockedHesInduction(notch.CanonicalHesInduction):
    source = (
        "PMID 16256737, direction only. Keep the l04_hes1_maml1 weight, "
        "twice basal, while HIF1A is docked. RNA joins the shared "
        "nuclear HES1 pool."
    )


docked = cell.stock(nucleus, "hes1_nicd1_rbpj_maml1_hif1a", U)
# Available HIF1A has its one policy in l07_hif1an. The ternary-bound
# promoter is now drawn by ternary release and by this dock, so its
# policy is added in l04_hes1_maml1. The docked state is drawn only by
# its own release.
parts: tuple[Component, ...] = (
    HypoxicDock(reader=alpha, free=notch.bound, bound=docked).named("l07b_hes1_hif1a_dock"),
    DockedHesInduction(bound=docked, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                       actb=tx.actb_available, aldh2=tx.aldh2_available,
                       rna=hes.rna).named("l07b_hes1_hif1a_induction"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
