"""O95502. Occupying NPTXR: separate the physical interaction from the
one demonstrated change in activity.

NPTXR (neuronal pentraxin receptor, NPR) is a single-pass type II
membrane protein whose pentraxin domain faces the synaptic cleft
(UniProt O95502, 2026_04; GO:0098978 is_active_in glutamatergic
synapse, IDA, PMID 27986928).

Physical interaction, no activity change asserted here. Dodds et al.
1997, J Biol Chem 272(34):21488-94, doi:10.1074/jbc.272.34.21488,
rat brain and transfected cells: NPR co-immunoprecipitates with
neuronal pentraxins 1 and 2 and carries a C-terminal pentraxin domain
behind an N-terminal transmembrane segment. Occupancy by an NPTX1
assembly is modeled as a reversible contact with no change in any
rate. It is a bookkeeping state, not an effect.

Demonstrated change in activity. Cho et al. 2008, Neuron
57(6):858-871, doi:10.1016/j.neuron.2008.01.010, PMID 18367087,
rodent hippocampal and cerebellar neurons: group I metabotropic
glutamate receptors (mGluR1/5) activate TACE/ADAM17, TACE cleaves NPR
and releases a soluble pentraxin domain, cleaved NPR accumulates in
endosomes colocalized with AMPA receptors, and the cleavage is
required for mGluR1/5-dependent AMPA receptor internalization and
LTD. The authors read the endosomal colocalization as the cleaved
ectodomain capturing AMPA receptors for endocytosis; that reading is
adopted here as the modeled step and labeled as their interpretation,
not as a measured rate.

What changes over time, and what another component sees. An mGluR1
occupancy input (l12_grm1) gates ADAM17 capture of surface NPTXR, so
the sheddase pool l07_nrg1, l09_vasn and l11_epgn draw on is
transiently occupied here too. Cleavage yields a membrane stub and a
soluble pentraxin domain; the soluble domain takes surface GluA4
(l12_gria4) into the endosomal GluA4 pool (l12_prrt1), where PRRT1
assisted recycling and the l12_gria4 sodium influx both respond. The
captured receptor is still in the membrane until it is internalized,
so it keeps conducting through the l06_nptx1 ClusteredEntry
coefficient, unchanged.

Scope. The GluA4 homomeric cohort follows the pentraxin modules
already in this cell (l06_nptx1, l12_gria4), whose subunit comes from
Sia et al. 2007 (PMID 17610819): the NP1 pentraxin domain binds the
GluA4 N-terminal domain. Cho 2008 worked on hippocampal and
cerebellar AMPA receptors, so applying its direction to the GluA4
cohort here is a transfer, not a measurement. Cleavage of the
NPTX1-occupied receptor is not resolved; only free surface NPTXR is
cut here, and the contact is reversible, so the anchor shifts the
timing of pentraxin availability rather than its total. As in
l11_copii and l02_nrxn2, cytosol indexes transport stages and the
membrane face. Implemented and parse-checked only. Not exercised in
a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_nptx1 import ClusteredEntry, free as nptx1_assembly
from runs.contributions.l07_nrg1 import NrgShedding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_epgn import enzyme
from runs.contributions.l12_gria4 import surface as gria4_surface
from runs.contributions.l12_grm1 import occupied as grm1_occupied
from runs.contributions.l12_prrt1 import internal as gria4_endosomal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PentraxinAnchor(TransContact):
    source = (
        "Dodds 1997 doi:10.1074/jbc.272.34.21488 reports the NPR-NP1 "
        "and NPR-NP2 interaction without an affinity or a residence "
        "time. Borrowed: the l02_nrxn2 surface contact, 1/(U T) "
        "association and 0.5/T release, as used for the l06_nptx1 "
        "GluA4 hold. Assumed: one NPTX1 assembly per NPTXR chain. "
        "This state changes no rate. Its only modeled consequence is "
        "that an occupied chain is counted apart from the free surface "
        "pool the sheddase draws on. Cleavage of the occupied form is "
        "not resolved, and the contact is reversible, so the anchor "
        "redistributes the extracellular assembly rather than removing "
        "it. 'receptor' is surface NPTXR and 'sites' the l06_nptx1 "
        "extracellular NPTX1 assembly, which keeps its owner there."
    )


class GatedShedCapture(Component):
    source = (
        "Cho 2008 PMID 18367087: group I mGluR activation (DHPG) "
        "drives TACE/ADAM17 cleavage of NPR, with low cleavage in the "
        "absence of agonist. The reported time course and cleaved "
        "fraction were not available here, so the recruitment step is "
        "effective. Borrowed: 1/(U T) effective ADAM17 surface contact "
        "and 0.5/T unproductive escape from l07_nrg1 NrgCapture, which "
        "l09_vasn reuses for vasorin, so competing substrates and "
        "NPTXR meet the sheddase on the same terms. Borrowed from "
        "l05_plcb4: a 1 U occupancy midpoint for the metabotropic "
        "input. Assumed: an agonist-independent fraction of 0.1, so "
        "the relative recruitment factor runs from 0.1 to 1.1. The "
        "gate absorbs everything between mGluR1 occupancy and active "
        "sheddase at the synapse, which Cho 2008 did not resolve into "
        "steps. The denominator cannot vanish: half is 1 U."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    basal = parameter(0.1, nonnegative=True)
    engage = cycle(
        rate=association * enzyme * substrate * (basal + signal / (half + signal)),
        per_cycle=[spend(1, enzyme), spend(1, substrate), form(1, held)],
        publish_extent=True,
    )
    leave = cycle(
        rate=escape * held,
        per_cycle=[spend(1, held), form(1, enzyme), form(1, substrate)],
    )


class NptxrShedding(NrgShedding):
    source = (
        "Cho 2008 PMID 18367087. One membrane stub and one released "
        "pentraxin domain per cleavage, with the sheddase returned. "
        "Borrowed: the 1 T catalytic delay of l07_nrg1 and l09_vasn. "
        "Water buffered. The stub is a cumulative count of cleavage "
        "events and is given no loss here, as for the NRG1 and "
        "vasorin stubs."
    )


class CleavedCapture(Component):
    source = (
        "Cho 2008 PMID 18367087, the authors' proposed mechanism: "
        "cleaved NPR captures AMPA receptors for endocytosis and "
        "accumulates with them in endosomes. The released fragment "
        "carries the pentraxin domain that binds the GluA4 N-terminal "
        "domain in Sia 2007 PMID 17610819, which is why the soluble "
        "form can take a surface tetramer. Borrowed: 1/(U T) capture, "
        "the pentraxin contact rate used in l06_nptx1. Assumed: one "
        "tetramer per released domain, an irreversible capture, since "
        "no return step is reported, and 1/T internalization, on the "
        "scale of the other single-step delays in this cell and faster "
        "than the 0.4/T basal retrieval of l12_prrt1, so the gated "
        "route dominates while it is on. Both partners are followed: "
        "the receptor joins the endosomal GluA4 pool l12_prrt1 owns "
        "and the domain joins an endosomal NPR pool owned here."
    )
    soluble: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * soluble * exposed,
        per_cycle=[spend(1, soluble), spend(1, exposed), form(1, captured)],
    )
    internalize = cycle(
        rate=uptake * captured,
        per_cycle=[spend(1, captured), form(1, internal), form(1, arrived)],
        publish_extent=True,
    )


# Declared and owned here. Surface GluA4 keeps its owner (l12_gria4), the
# endosomal GluA4 pool l12_prrt1, the extracellular NPTX1 assembly
# l06_nptx1, surface ADAM17 l11_epgn and mGluR1 occupancy l12_grm1. Each
# of those already carries exactly one allocation policy, so none is
# added here.
surface, anchored, engaged, stub, soluble, captured, endosomal = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_nptxr", "surface_nptxr_nptx1", "adam17_nptxr", "nptxr_stub",
        "soluble_nptxr_pentraxin_domain", "soluble_nptxr_gria4", "endosomal_nptxr",
    )
)
parts: tuple[Component, ...] = (
    PentraxinAnchor(receptor=surface, sites=nptx1_assembly, occupied=anchored,
                    ).named("l05b_nptxr_nptx1_anchor"),
    GatedShedCapture(enzyme=enzyme, substrate=surface, held=engaged, signal=grm1_occupied,
                     ).named("l05b_nptxr_adam17_capture"),
    NptxrShedding(held=engaged, enzyme=enzyme, stub=stub, released=soluble,
                  ).named("l05b_shed_nptxr"),
    CleavedCapture(soluble=soluble, exposed=gria4_surface, captured=captured,
                   internal=gria4_endosomal, arrived=endosomal,
                   ).named("l05b_nptxr_glua4_capture"),
    # A captured tetramer is still in the membrane, so it conducts with the
    # unchanged l12_gria4 coefficient reused by l06_nptx1. No measurement
    # shows a pentraxin changing AMPA receptor gating. Other permeant ions
    # omitted as there.
    ClusteredEntry(held=captured, outside=sodium_out, inside=sodium_in,
                   ).named("l05b_nptxr_captured_entry"),
    # Two components draw on each of these, so each needs one policy.
    Access(pool=surface).named("l05b_nptxr_surface_access"),
    Access(pool=engaged).named("l05b_nptxr_engaged_access"),
    Access(pool=soluble).named("l05b_nptxr_soluble_access"),
    synthesis(surface, 0 * U / T, source=(
        "No NPTXR message or translation is modeled in this cell, so this "
        "is the one effective supply for the surface pool. It absorbs "
        "transcription, translation, and the ER, Golgi and surface "
        "delivery of a type II membrane protein, none of them resolved. "
        "Zero by default: the route is activated by a surface NPTXR pulse "
        "or by raising this rate."
    )),
    degradation(surface, 0.05 / T, source=(
        "No NPTXR surface half-life was found. Borrowed: the 20 T mean "
        "surface lifetime assumed for ADAM17 in l11_epgn, slow against "
        "shedding. Replaceable."
    )),
    degradation(soluble, 0.1 / T, source=(
        "Assumed 10 T mean life for the released pentraxin domain, "
        "covering diffusion out of the cleft and extracellular clearance. "
        "Matches the assumed outside lifetime of the l06_nptx1 NPTX1 "
        "assembly, so the two extracellular pentraxin species clear on "
        "one scale."
    )),
    degradation(endosomal, 0.1 / T, source=(
        "Cho 2008 PMID 18367087 shows cleaved NPR accumulating in "
        "endosomes but reports no residence time. Assumed 10 T to "
        "lysosomal loss. The GluA4 it arrived with is not retired with "
        "it: that tetramer stays in the l12_prrt1 recycling balance."
    )),
)
# Unknown, not zero: no absolute NPTXR abundance is asserted. An empty
# start keeps the shared run quiet. To exercise the route, add surface
# NPTXR alongside the existing GluA4, extracellular NPTX1, surface
# ADAM17 and mGluR1 inputs, and compare bath glutamate on and off: the
# mGluR1 gate is what turns capture into internalization. Counts: surface
# plus anchored plus engaged plus stub tracks cumulative NPTXR supply,
# and soluble plus captured plus endosomal tracks released domains.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
