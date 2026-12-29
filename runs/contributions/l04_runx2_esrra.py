"""ERRalpha with PGC-1alpha takes the RUNX2 distal promoter too.

Reactome R-HSA-8939929 (release 99, nucleoplasm): ESRRA:PPARGC1A binds
the RUNX2 gene promoter. Kammerer et al. 2013 (Mol Cell Endocrinol
PMID 23403054): estrogen receptor alpha and estrogen-related receptor
alpha are both transcriptional regulators of the Runx2-I isoform, the
distal-promoter product. The abstract gives no element, occupancy,
fold change or rate.

The arm its own module left open. l04b_runx2_esr1 built the estrogen
response element of this promoter from the same paper and recorded
that the ERRalpha arm has its own nuclear pool in l03_esrra and
belonged to another author, unknown there rather than zero. This file
adds it, and l04_runx2_dlx5 added the homeodomain arm, so the one
distal promoter now carries the three inputs the events name and they
compete for the same cohort.

Reused stocks, nothing new. Available ERRalpha is the nuclear pool of
l03_esrra, with its one policy there, which its own autoregulatory
locus also draws on. The coactivator is the deacetylated, doubly
phosphorylated PGC-1alpha of l10_pgc1a, the active form that the NRF1,
GABPA, PERM1, TFAM, TFB1M, TFB2M, SIRT3, CPT1A and ACOX1 routes draw
on; it had no allocation policy despite those spenders, so its one
policy is added in its owner's file with this change. The promoter
cohort, the message, its decay and the translation into eligible
RUNX2 stay with l04b_runx2_esr1, whose promoter policy covers this
third draw.

Model. One ERRalpha and one active PGC-1alpha take a vacant distal
promoter together, in one concerted reversible step, and all three
return on release. The occupied element takes the same small Pol II
completion share as the estrogen and homeodomain elements, so the
three are alternatives on one promoter copy.

What changes. RUNX2 output now follows the receptor that the same
paper puts beside ERalpha, and it is coupled to the coactivator that
the mitochondrial programme competes for: each occupied element is
one PGC-1alpha withheld from the NRF1, GABPA and TFAM routes and one
ERRalpha withheld from its own locus, so a cell running respiratory
biogenesis has less of both for this promoter. Downstream, more RUNX2
reaches SP7 pairing, the SMAD6 OSE2 element, the BGLAP and COL1A1
promoters, the HEY1 and HDAC6 holds, the ZNF521 attenuation and SKP2
tagging. Sum the vacant, estrogen, homeodomain and this state for the
promoter.

Assumed. One receptor and one coactivator per promoter, the 1/(U² T)
concerted association and 2 T residence used for other concerted
occupancies in this cell, and the same completion share as the other
two arms: the regulation is measured, these are not. The receptor and
coactivator are returned intact, as l03_atp5b_promoter does for its
respiratory targets. Whether the two arrive together or in order is
not resolved and the concerted step absorbs it. Implemented without a
run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04b_runx2_esr1 as gene, transcription as tx
from runs.contributions.l03_esrra import receptor
from runs.contributions.l10_pgc1a import product
from runs.nuclear_inventory import cell, nucleus


class CoactivatedElement(Component):
    source = (
        "R-HSA-8939929; PMID 23403054: ERRalpha regulates the Runx2-I "
        "isoform. One receptor and one active PGC-1alpha per promoter. "
        "Assume the 1/(U² T) concerted association and 2 T residence "
        "used for other concerted occupancies, with both partners "
        "returned intact as in l03_atp5b_promoter. Not measured."
    )
    factor: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * factor * coactivator * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, factor), spend(1, coactivator), move(1, vacant, bound)],
        publish_extent=True,
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[form(1, factor), form(1, coactivator), move(1, bound, vacant)],
    )


occupied = cell.stock(nucleus, "runx2_distal_promoter_esrra_pgc1a", U)
# ERRalpha keeps its one policy in l03_esrra and the distal promoter
# its own in l04b_runx2_esr1, which also keeps the message, its decay
# and the translation. Active PGC-1alpha gains its one policy in its
# owner's file, l10_pgc1a, with this change. This state is drawn only
# by its own release.
parts: tuple[Component, ...] = (
    CoactivatedElement(factor=receptor, coactivator=product, vacant=gene.vacant, opened=ac.opened,
                       closed=ac.closed, bound=occupied).named("l04_runx2_esrra_binding"),
    gene.Runx2DistalOutput(productive=ac.productive, actb=tx.actb_available,
                           aldh2=tx.aldh2_available, available=occupied,
                           message=gene.message).named("l04_runx2_esrra_output"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
