"""ADIPOQ from a PPARG:RXRA PPRE with ASCOM, into the adiponectin pool.

R-HSA-9856211 puts ADIPOQ among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex. The event cites PMID
12829629 and lists ASH2L, DPY30, KDM6A, NCOA6, PAXIP1, MED1 and MED10
as regulators without stoichiometry.

Measured, human promoter. Iwaki 2003 (PMID 12829629, Diabetes)
identified a functional PPAR-responsive element in the human
adiponectin promoter, showed the PPARgamma/RXR heterodimer binding it
directly and raising promoter activity, and found that point mutation
of the PPRE markedly reduced basal transcription and completely
blocked thiazolidinedione-induced transactivation in adipocytes. That
is direction and necessity, not an occupancy or an elongation rate.
The same paper puts LRH-1 (NR5A2) on a second element that augments
the PPARgamma response; LRH-1 has no stock here and is unknown, not
zero. Ligand is implicit: the pair of l04_pparg_rxra carries no
thiazolidinedione state, so this element reports the unliganded,
basal arm that the PPRE mutation also removed.

Borrowed, mammalian differentiation. PMID 24368734, already used by
l07_kmt2d and l07_kmt2c, places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers.

Reuse rather than rebuild. l04_acsl1_pparg already resolved this
event's sibling R-HSA-9859188 at ACSL1 and left a factory for further
PPARgamma targets. Call it for ADIPOQ, so the ADIPOQ element, its
PPARgamma2:RXRalpha occupancy, the held KMT2D or KMT2C WRAD complex
standing for the ASCOM core, the single productive state and the
message decay all keep the ACSL1 form and rates: 0.001 U element
weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T) capture
and 0.5/T release for one assembled complex, and the MNT completion
weight per element holding ASCOM. NCOA6, PAXIP1, KDM6A and the
Mediator subunits stay implicit and permissive there, as at ACSL1.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair of l04_pparg_rxra, so ADIPOQ competes with
the ELOVL3 cohort of l10_pparg and the ACSL1 element for that pair and
for the RXRalpha pool of l10_fxr_p160; and it holds one assembled
KMT2D or KMT2C complex away from enhancer H3K4 methylation in
l07_kmt2d and l07_kmt2c. The new message draws the shared ribosome
pool of runs.contributions.translation.

Then the product leaves the cell. The extracellular adiponectin stock
of l03_adipor1 had no source at all: it started at zero and only
receptor dissociation returned it, so the ADIPOR1 and ADIPOR2 branches
could not run without a hand-set pulse. Secretion here supplies it, so
PPARgamma2 at the ADIPOQ PPRE now reaches ADIPOR1 occupancy, the
calcium entry it gates, CaMKK2 and the AMPK pool of l10_ampk, and
ADIPOR2 ceramidase turning surface d18:1/18:0 ceramide into
sphingosine and stearate.

Lumped in the one secretion step, with its owner here: signal peptide
cleavage, ER disulfide formation and the ERp44-dependent retention
that controls assembly, Golgi transit and exocytosis. Phillips 2009
(PMID 19622782, humans with type 2 diabetes on thiazolidinedione and
metformin) found cellular adiponectin content and the secreted
high-molecular-weight share moving separately, which is why secretion
stays an explicit first-order step rather than part of translation.
Borrow 0.5/T, the 2 T secretory interval of the PMEL route in
l05_mitf. Assumed, and the first replaceable number here: one
completed chain counts as one binding-competent assembly, as
l03_adipor1 already counts its ligand. The real trimer and
high-molecular-weight stoichiometry (three chains per trimer, four to
six trimers per high-molecular-weight form) is not resolved, so this
overstates receptor-competent units by the multimer order.

Also assumed, and owned here because this file is what makes the pool
non-zero: a 0.05/T effective clearance of extracellular adiponectin,
standing for diffusion out of the pericellular space and systemic
removal. No rate was found for a single-cell boundary. Without it the
pool would only integrate.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are all optional pulses in their owners, so the branch is
silent in the generic baseline. Compare a PPARgamma2 pulse at low and
high assembled KMT2D, and follow the message, secreted adiponectin,
ADIPOR1-gated calcium with AMPK, ADIPOR2 ceramide turnover, and the
pair and WRAD complexes the other elements lose. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_acsl1_pparg as ascom, translation as tr
from runs.contributions.l03_adipor1 import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AdiponectinSecretion(Component):
    source = (
        "PMID 19622782 keeps assembly and release separate from "
        "synthesis. Borrow the 0.5/T maturation of the PMEL secretory "
        "route in l05_mitf, a 2 T interval from completed chain to "
        "extracellular assembly. It absorbs signal peptide cleavage, ER "
        "disulfide formation with ERp44 retention, Golgi transit, "
        "exocytosis and the whole multimer stoichiometry, counting one "
        "completed chain as one binding-competent assembly."
    )
    precursor: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    release = flow(source=precursor, target=secreted,
                   rate=delivery * precursor, publish_total=True)


# The element, the pair occupancy, the held ASCOM core, both outputs,
# the message and its decay and the one policy on the occupied element
# all come from the ACSL1 factory, with the ADIPOQ label.
promoter, amounts, message = ascom.ascom_message("adipoq")
engaged = cell.stock(cytosol, "adipoq_ribosomes", U)
precursor = cell.stock(cytosol, "new_adiponectin", U)
# The message is drawn only by its decay, the completed chain only by
# secretion, so neither needs a policy. Extracellular adiponectin keeps
# its one declaration and start in l03_adipor1 and its one sharing
# policy in l10_adipor2; this file adds only a source and the loss.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("l07_translate_adipoq"),
    AdiponectinSecretion(precursor=precursor, secreted=ligand).named("l07_adiponectin_secretion"),
    degradation(ligand, 0.05 / T,
                source="Assume 20 T effective clearance of extracellular adiponectin, "
                       "lumping diffusion from the pericellular space and systemic removal. "
                       "No single-cell rate found; the pool had no loss before."),
)
# No ribosomes engaged and no completed chains at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U, precursor: 0 * U}
