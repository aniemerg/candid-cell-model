"""FOXG1 holds the FOXO:SMAD complex away from the CDKN1A promoter.

Reactome R-HSA-9618021 (release 99, nucleoplasm): FOXG1 binds
FOXO:SMAD complexes. Seoane et al. 2004 (Cell 117:211, PMID
15084259), neuroepithelial and glioblastoma cells: Smad proteins
activated by TGF-beta form a complex with FoxO proteins to turn on
the growth inhibitory gene p21Cip1, and this is negatively
controlled both by the PI3K pathway, which keeps FoxO out of the
nucleus, and by the telencephalic development factor FoxG1, which
binds FoxO-Smad complexes and blocks p21Cip1 expression. The
abstract gives no affinity, stoichiometry or fold change.

Reused stocks. The substrate is the FOXO3:SMAD3:SMAD4 complex of
l07_foxo3_smad3, assembled from the SMAD3 trimer of l07_smad7_pai
and the nuclear FOXO3 of l04_foxo3, with its one policy in that
module. The CDKN1A slot, its template weight and its message belong
to l07_noc2l, shared with p53, TAp63, FOXO3 alone and FOXO1. The
other arm of the measurement, PI3K control of FOXO localisation, is
already the YWHAZ export of l04_foxo3 and needs nothing here.

New stock. FOXG1 had none. Free nuclear FOXG1 is declared here with
one supply and one loss. Supply is zero by default, an optional
telencephalic context, as for the other context-specific factors in
this cell.

Model. One FOXG1 takes one free FOXO:SMAD complex into a held state
and both return on release. The held complex has no promoter
contact, which is how the measured block on p21 expression is
represented: FOXG1 acts before DNA, not on an occupied promoter.

What limits. With no FOXG1 nothing is held, whatever the complex.
With FOXG1 supplied, the complex is the scarce partner, since it
exists only where a TGF-beta pulse and nuclear FOXO3 meet. Each held
complex is one withheld from the CDKN1A slot, so p21 message and
protein fall and the slot is left to p53, TAp63 and the FOXO3 and
FOXO1 routes, which then compete for it less. While held, its FOXO3
is also kept from the CAV1 and RBL2 promoters, the catalase response
and CBP acetylation, and its SMAD3:SMAD4 from the trimer's other
uses, because neither is returned until release. Sum the free and
held complex for the trimer and for FOXO3 totals.

Assumed. A 1:1 contact with the 1/(U T) encounter and 2 T residence
used for other nuclear readers, since the paper gives none. Treating
the held complex as wholly unable to reach the promoter is an upper
bound on a block the paper reports qualitatively. FOXO1, FOXO4 and
the SMAD2 complexes that the event lists as alternatives have no
assembled FOXO:SMAD form in this cell, so only the FOXO3 complex is
held: unknown, not zero. A 10 T lifetime for free FOXG1 follows
other free nuclear factors, and held FOXG1 is exempt. No FOXG1
target gene of its own is represented. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_foxo3_smad3 import complex_
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FoxgCapture(NucleosomeContact):
    source = (
        "R-HSA-9618021; PMID 15084259: FoxG1 binds FoxO-Smad complexes "
        "and blocks p21 expression. Assume a 1:1 contact, 1/(U T) "
        "encounter and 2 T residence, as for other nuclear readers. No "
        "measured affinity."
    )


foxg1 = cell.stock(nucleus, "free_foxg1", U)
held = cell.stock(nucleus, "foxg1_foxo3_smad3_smad4", U)
# The FOXO:SMAD complex keeps its one policy in l07_foxo3_smad3.
# Capture and loss both draw free FOXG1, owned here. The held state is
# drawn only by its own release.
parts: tuple[Component, ...] = (
    synthesis(foxg1, 0 * U / T, source=(
        "Optional telencephalic FOXG1 input. Zero by default: this cell "
        "is not given a regional identity, so its amount is unknown.")),
    degradation(foxg1, 0.1 / T, source=(
        "Assume a 10 T lifetime for free FOXG1, as for other free nuclear "
        "factors. Held FOXG1 is exempt.")),
    FoxgCapture(reader=foxg1, free=complex_, bound=held).named("l04_foxg1_foxo_smad_capture"),
    RemodelerAccess(pool=foxg1).named("l04_free_foxg1_access"),
)
start: dict[Stock, Quantity] = {foxg1: 0 * U, held: 0 * U}
