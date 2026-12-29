"""Let ARC pull endophilin-3 and dynamin-2 together and take surface GluA1
off the membrane, which is the one direction this cell's AMPA traffic lacked.

Reactome R-HSA-9619838 "ARC binds DNM2 and SH3GL3" (human release 99, in
R-HSA-9031628 NGF-stimulated transcription), whose output is the
ARC:DNM2:SH3GL3 complex.

Measured context. PMID 17088211 (Chowdhury et al., Neuron 2006) is the
mechanism: Arc/Arg3.1 interacts with the endocytic machinery, endophilin
and dynamin, and regulates AMPA receptor trafficking, raising receptor
endocytosis. PMID 17088212 (Rial Verde et al., Neuron 2006) gives the
functional consequence in the same issue: raising Arc expression reduces
AMPA receptor-mediated synaptic transmission. PMID 9808461 (Steward et
al., Neuron 1998) is why the Arc input here is an optional pulse rather
than a standing pool: Arc is an immediate-early product whose message
localises near activated synapses, so it exists only after activity. PMID
29559111 (Epstein and Finkbeiner, Semin Cell Dev Biol 2018) reviews the
cascades that regulate Arc and is context only. None of them reports an
affinity, a rate or a stoichiometry, so every constant here is borrowed
or assumed.

What was missing and what this adds. l08_gria1 holds the GluA1 tetramer
pools and l12_prrt1 runs their traffic, but that module's retrieval is a
single unassisted first-order step with PRRT1-assisted return: there is
no regulated, factor-dependent internalisation, so nothing in the cell
could increase AMPA endocytosis. This arm is that step. ARC, endophilin-3
and dynamin-2 form one complex, the complex drives surface GluA1 into the
endosomal pool at the cost of one GTP for the scission, and all three
partners are returned, so the complex is catalytic and nothing but the
receptor moves.

What another component sees. Surface GluA1 is the shared quantity: the
channel in l08_gria1 passes sodium and calcium in proportion to it, so
internalising receptors lowers the calcium this cell supplies to SERCA
and the calcium-dependent readers downstream, which is the l04b version
of what PMID 17088212 measured. The endosomal pool it fills is the one
PRRT1 competes for in l12_prrt1, so assisted return and IGSF11 surface
holding in l01_igsf11 both see the change. Free SH3GL3 is the other
shared partner: l11_sh3gl3 pairs it with SH3GL1 and puts it on coated
pits, so an ARC complex withholds endophilin from the EPN3 coat; its one
allocation policy is added with its declaration there, and surface GluA1
gains its one policy with its declaration in l08_gria1 for the draw this
adds. The GTP comes from the shared cytosolic pool of l10_cyclase and
leaves as GDP and phosphate, the convention every nucleotide debit here
follows.

Ownership of the two new pools. Nothing in this cell owned ARC or DNM2.
Both are declared here with one supply and one loss each, both optional
and zero by default: ARC because it is an activity-induced product whose
gene is not modelled, which is what its supply absorbs, and DNM2 because
no abundance for it is available. With neither supplied this route is
silent and AMPA traffic behaves exactly as before, which is the test that
nothing already working was disturbed.

Assumed. One ARC, one SH3GL3 and one DNM2 per complex, assembled in one
step at the three-partner 1/(U² T) scale and 2 T lifetime used for the
ERBB4 repressor complex in l04_gfap_erbb4, with nuclear entry and
dendritic localisation absorbed. One GTP per internalised tetramer
understates dynamin's real consumption, which is one per constriction
cycle, and is recorded as a minimum. Endophilin-2 (SH3GL1), which the
same paper names alongside endophilin-3, is left to the SH3GL1 pool's
owner. The complex is assumed not to act on the PRRT1-bound or
IGSF11-held cohorts, only on free surface receptors.

Supply ARC and DNM2 and compare surface and endosomal GluA1, the calcium
flux, the EPN3 coat occupancy and the GTP pool against a run with ARC
absent. Illustrative, not a prediction. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_sh3gl3 as endophilin
from runs.contributions.l08_gria1 import surface, internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArcEndocyticComplex(Component):
    source = (
        "PMID 17088211 for the ARC contact with endophilin and dynamin. "
        "One of each per complex in a single step, at the three-partner "
        "1/(U² T) association and 2 T lifetime borrowed from the ERBB4 "
        "s80:TAB2:NCOR1 assembly of l04_gfap_erbb4. Separation returns "
        "all three. No measured affinity or order is available."
    )
    arc: Stock = reads_amount(U)
    endophilin: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=association * arc * endophilin * dynamin,
        per_cycle=[spend(1, arc), spend(1, endophilin), spend(1, dynamin), form(1, complexed)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, arc), form(1, endophilin), form(1, dynamin)],
    )


class ArcInternalisation(Component):
    source = (
        "PMID 17088211 and PMID 17088212 for raised AMPA endocytosis and "
        "reduced transmission with more ARC. Assume 1/(U T) productive "
        "encounters between one complex and one surface tetramer, the "
        "scale used for the other cytosolic contacts here, and one GTP "
        "per internalised tetramer as a minimum for the scission. The "
        "complex is returned intact, so it is catalytic."
    )
    complexed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    taken: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    uptake = parameter(1 / (U * T), nonnegative=True)
    pull = cycle(
        rate=uptake * complexed * exposed * donor / (1 * U),
        per_cycle=[move(1, exposed, taken), move(1, donor, spent), form(1, phosphate)],
        publish_extent=True,
    )


arc, dnm2, complexed = (cell.stock(cytosol, key, U) for key in (
    "available_arc", "available_dnm2", "arc_sh3gl3_dnm2",
))
# Free SH3GL3 gains its one policy with its declaration in l11_sh3gl3 and
# surface GluA1 gains its one policy with its declaration in l08_gria1,
# both for the draws this adds. The endosomal pool keeps its policy in
# l12_prrt1 and the nucleotide pools their buffered treatment. The three
# stocks declared here each have two draws, so their policies sit here.
parts: tuple[Component, ...] = (
    ArcEndocyticComplex(arc=arc, endophilin=endophilin.a3, dynamin=dnm2,
                        complexed=complexed).named("l04b_arc_sh3gl3_dnm2_assembly"),
    ArcInternalisation(complexed=complexed, exposed=surface, taken=internal, donor=gtp,
                       spent=gdp, phosphate=phosphate_c).named("l04b_arc_gria1_uptake"),
    Access(pool=arc).named("l04b_available_arc_access"),
    Access(pool=dnm2).named("l04b_available_dnm2_access"),
    Access(pool=complexed).named("l04b_arc_complex_access"),
    synthesis(arc, 0 * U / T, source=(
        "Optional activity-induced ARC pulse, zero by default. Absorbs the "
        "immediate-early transcription, dendritic localisation of the message "
        "(PMID 9808461) and local translation, none of which is modelled.")),
    degradation(arc, 0.25 / T, source=(
        "Assume a 4 T lifetime for the free pool, shorter than the other "
        "regulators here because ARC is a short-lived immediate-early product. "
        "Borrowed, not measured.")),
    synthesis(dnm2, 0 * U / T, source="Optional DNM2 pulse; no abundance for it is available here."),
    degradation(dnm2, 0.1 / T, source="Borrow the 10 T free lifetime used for other cytosolic enzymes here."),
)
start: dict[Stock, Quantity] = {arc: 0 * U, dnm2: 0 * U, complexed: 0 * U}
