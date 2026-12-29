"""SALL4 brings NuRD to a second repressible PTEN element.

Reactome R-HSA-8943780 (release 99, nucleoplasm): SALL4 recruits NuRD
to the PTEN gene, the complex named with GATAD2A or GATAD2B, HDAC2,
MBD3, MTA2 and MTA3. Measured:
- Lu et al. 2009 (PLoS One 4:e5577, PMID 19440552): the stem cell
  factor SALL4 represses the transcription of PTEN and SALL1 through
  an epigenetic repressor complex.
- Gao et al. 2013 (Blood 121:1413, PMID 23287862): SALL4 can be
  targeted by interrupting its interaction with that epigenetic
  complex, which is the NuRD complex.
Neither abstract gives an element, an occupancy, a fold change or a
rate.

The second repressor on this gene. l07_pten_p53 built the p53 arm and
listed SALL4 among the regulators it did not assign; l04_pten_maf1
added the MAF1 activating arm and l04_pten_nr2e1 the TLX repressing
one. The PTEN promoter carries several regulatory regions, so this is
its own repressible element cohort rather than a second claim on the
TLX region, and it writes into the same induced PTEN message.

New stock. SALL4 had none. Free nuclear SALL4 is declared here with
one supply and one loss, and nowhere else, and it is supplied, so the
element is repressed at rest and a comparison can lift it. The
complex it recruits needs nothing new: the shared nuclear NuRD of
runs.nuclear_inventory, with its one policy in l07_pwwp2a, is the
pool that the ZGPAT contact at EGFR, the EGR2:NAB2 silencing of ID4
and the other NuRD routes draw on.

Model. Reuse the ZipCapture of l07_zgpat unchanged, which lumps
recruitment and promoter contact into one step: one SALL4 and one
NuRD take a vacant element together and all three return on release.
The vacant element takes the l04_mnt completion share and the
silenced one writes nothing.

Which partner limits, and what sees it. SALL4 is held near 1 U here,
so NuRD limits whenever the other routes are drawing on it: ZGPAT at
EGFR, EGR2:NAB2 at ID4 and the rest compete with this element for the
same complex, and a cell spending NuRD elsewhere derepresses PTEN.
Downstream, less PTEN leaves more substrate for the AKT routes it
opposes and less for FRK marking, STUB1 docking and the PTEN
deubiquitinase. Sum the vacant and silenced states for this element,
and count one SALL4 and one NuRD in the silenced state.

Assumed. One SALL4 and one NuRD per element, with the 1/(U² T) lumped
capture and 2 T residence of l07_zgpat: the repression and the
interaction are measured, these are not. Treating the silenced
element as wholly unproductive is an upper bound. The GATAD2A or
GATAD2B, HDAC2, MBD3, MTA2 and MTA3 members the event names are not
separated from the shared NuRD pool, and no deacetylation is written
for the bound complex, so the repression acts by occupancy alone:
both are unknown here, not zero. SALL1, the other gene of PMID
19440552, has no stock. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_pten_p53 as gene, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_zgpat import ZipCapture
from runs.nuclear_inventory import cell, nucleus, nurd
from runs.protein_turnover import degradation, synthesis


class Sall4Capture(ZipCapture):
    source = (
        "R-HSA-8943780; PMIDs 19440552 and 23287862: SALL4 represses "
        "PTEN through an epigenetic complex, the NuRD complex. One "
        "SALL4 and one NuRD per element. Borrow the 1/(U² T) lumped "
        "recruitment and promoter contact and the 2 T residence of "
        "l07_zgpat, which does the same for ZGPAT at EGFR."
    )


class Sall4ElementOutput(MNTTemplate):
    source = (
        "Direction only: this is a repressed arm, so the vacant element "
        "takes the l04_mnt completion share and the silenced one writes "
        "nothing, an upper bound on the measured repression."
    )


sall4 = cell.stock(nucleus, "free_sall4", U)
vacant, silenced = element = tuple(cell.stock(nucleus, key, U) for key in (
    "pten_sall4_element_vacant", "pten_sall4_element_silenced",
))
# The shared NuRD complex keeps its one policy in l07_pwwp2a and the
# induced PTEN message its decay and translation in l07_pten_p53.
# Capture and loss draw free SALL4, so its policy is owned here. Both
# element states have one draw each.
parts: tuple[Component, ...] = (
    synthesis(sall4, 0.1 * U / T, source=(
        "Assume supply balancing loss at 1 U free SALL4, so the element "
        "is repressed at rest. Its amount here is not measured.")),
    degradation(sall4, 0.1 / T, source=(
        "Assume a 10 T lifetime for free SALL4, as for other free "
        "nuclear factors. Element-bound SALL4 is exempt.")),
    Sall4Capture(factor=sall4, partner=nurd, available=vacant,
                 occupied=silenced).named("l04_pten_sall4_capture"),
    Sall4ElementOutput(productive=ac.productive, actb=tx.actb_available,
                       aldh2=tx.aldh2_available, available=vacant,
                       message=gene.message).named("l04_pten_sall4_output"),
    RemodelerAccess(pool=sall4).named("l04_free_sall4_access"),
)
start: dict[Stock, Quantity] = {sall4: 0 * U, vacant: 0.001 * U, silenced: 0 * U}
