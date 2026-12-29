"""Phosphorylated NDEL1 keeps katanin p60 in the cytoplasm.

Q9GZM8 (NDEL1) with the katanin catalytic subunit. PMID 16203747
(Toyo-Oka et al. 2005, Hum Mol Genet 14:3113-3128; mouse Ndel1 null
and dominant-negative p60 in migrating neurons, with binding assays)
identified katanin p60 as a target of NDEL1, reported that CDK5
phosphorylation of NDEL1 facilitates the NDEL1:p60 interaction, found
that p60 accumulates abnormally in the nucleus of Ndel1 null mutants,
and found defective neuronal migration with an increased
nuclear-centrosomal distance on loss of NDEL1 or on dominant-negative
p60. So the measured consequence of the contact is where p60 is, not
how fast it severs, and that is what is built here.

Correcting the subunit from the source. The record names KATNB1
(Q9BVA0, p80) as the partner. PMID 16203747 concerns katanin p60, the
catalytic subunit, and does not report p80. The retention here
therefore draws on the free KATNA1 pool that l12_katnb1 owns, and the
p80 pairing route of that module is left untouched. For the same
reason the hepatocyte KATNB1 abundance supplied with the record
(1.2e4 copies/cell, PMID 35579278) is not used: it is the wrong
subunit for this mechanism, it is a liver value for a neuronal and
mitotic one, and l12_katnb1 already owns p80 supply and loss.

Which NDEL1 state, and why only one. The kinase in the record is
CDK5, so the state used is the dual CDK1-and-CDK5 marked NDEL1 of
l01_ndel1, which is the only state in the cell carrying a CDK5 mark.
The CDK1-primed-only state is left to that module's own LIS1 route.
Because the retention here is the second claim on the dual-marked
pool, this change also adds the single allocation policy that pool
was missing, in its owner's file.

What another component sees. Two pools are split by this. Every p60
held by NDEL1 is one fewer for p80 pairing in l12_katnb1, so fewer
rings complete into the l01_katanin active pool and less lattice
dimer is extracted into the shared soluble pool and the l06_ift74
traffic; KLHL42 (l01_klhl42) and KATNBL1 (l01_katnbl1) draw on that
same free p60. Running the other way, every dual-marked NDEL1 holding
p60 is one fewer retaining a LIS1 dimer in l01_ndel1, so more LIS1 is
free for dynein loading (l01_lis1_rab6) and PAF hydrolase assembly
(l06_pafah). Both partners are returned whole on release, and p60 is
conserved across the free, retained, paired, ring and nuclear states.

The nuclear pool, and what it absorbs. Free cytoplasmic p60 partitions
into the nucleus and returns more slowly, so at rest a little sits
there; retained p60 cannot enter, which is the whole mechanism, and
withdrawing NDEL1 lets the nuclear pool fill. That reproduces the
direction of the null phenotype without claiming an import receptor,
a nuclear substrate or a severing activity inside the nucleus:
nuclear p60 is simply out of reach of every cytoplasmic route. The
import and export rates are the replaceable part, chosen only so the
resting nuclear fraction is small and the null case is visible within
a pulse. The increased nuclear-centrosomal distance of the record is
a cell-shape readout with no counterpart in this cell and is not
modeled.

Units and provenance. Measured: the NDEL1:p60 interaction, its
enhancement by CDK5 phosphorylation, the nuclear accumulation of p60
without NDEL1, and the migration defect (PMID 16203747). Borrowed:
1/(U T) association and 0.5/T release, a 2 T dwell, from the
l12_katnb1 subunit pairing, reused here by subclass so a revision
there reaches this contact; two uses per T for a shared pool from
l09_turnover. Assumed: one p60 per NDEL1; a 1 T effective nuclear
entry and a 0.2/T return, giving a resting nuclear fraction near one
sixth of the unretained pool. No affinity, copy number or transport
rate is taken from any source.

Illustrative comparison, not a prediction. With the katanin pulse of
l01_katanin and l12_katnb1 supplied, give dual-marked NDEL1 at 0 and
1 U and compare nuclear p60, free cytoplasmic p60, completed rings,
extracted dimers and free LIS1 dimers. The zero case stands for the
null. Then raise p35:CDK5, which should move NDEL1 into the marked
state and deepen the retention. Implemented and parse-checked only;
not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ndel1 import marked
from runs.contributions.l12_katnb1 import KataninPair, first
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NdelRetention(KataninPair):
    source = (
        "PMID 16203747 gives a CDK5-phosphorylation-enhanced NDEL1:p60 "
        "contact with no affinity or stoichiometry. Assume one p60 per "
        "NDEL1 and reuse the l12_katnb1 subunit pairing scales, "
        "1/(U T) encounter and 0.5/T escape, unchanged. The retained "
        "complex has no severing activity of its own here; it is a "
        "holding state, which is what the record supports."
    )


class NuclearPartition(Component):
    source = (
        "PMID 16203747 reports p60 accumulating in the nucleus of "
        "Ndel1 nulls, with no import receptor, rate or nuclear "
        "substrate identified. Model unretained p60 only, entering at "
        "an assumed 1 T and returning at 0.2/T, so a small resting "
        "fraction sits in the nucleus and the fraction grows when "
        "NDEL1 is withdrawn. Nuclear p60 is out of reach of every "
        "cytoplasmic route and does nothing there. Both rates are "
        "replaceable and neither is fitted to any measurement."
    )
    free: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.2 / T, nonnegative=True)
    enter = flow(source=free, target=nuclear, rate=entry * free)
    leave = flow(source=nuclear, target=free, rate=exit_rate * nuclear)


held = cell.stock(cytosol, "cdk5_ndel1_katna1", U)
nuclear = cell.stock(nucleus, "nuclear_katna1", U)
parts: tuple[Component, ...] = (
    # Free p60 is policed by its owner's route (l01_klhl42 holds the one
    # policy on it) and the dual-marked NDEL1 pool is policed in l01_ndel1
    # by this change; neither gets a policy here. The retained complex and
    # the nuclear pool each have a single claim, so neither needs one.
    NdelRetention(scaffold=marked, partner=first, assembled=held).named("l12b_ndel1_katna1_retention"),
    NuclearPartition(free=first, nuclear=nuclear).named("l12b_katna1_nuclear_partition"),
)
# Count one p60 in each of free, retained, p80-paired, ring and nuclear
# states, and one NDEL1 in the retained state alongside the LIS1-bound
# states of l01_ndel1.
start: dict[Stock, Quantity] = {held: 0 * U, nuclear: 0 * U}
