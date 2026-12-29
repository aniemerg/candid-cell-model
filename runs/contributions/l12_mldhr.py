"""C0HLV8. The PTEN uORF micropeptide takes matrix NAD+ from the pool.

PMID 33406399 (Huang et al., Cell Metab 2021;33:128-144.e9, erratum
33:454) reports MP31, the micropeptide encoded by the upstream open
reading frame of PTEN, as a brake on lactate-to-pyruvate conversion in
mitochondria that works by competing with mitochondrial LDH for NAD+.
UniProtKB lists LDHA P00338 as the partner candidate for C0HLV8; the
paper itself names mitochondrial LDH, not the A chain, so which LDH
species is meant is unresolved and no LDHA contact is asserted here.

The state that matters and the substrate that responds. The acting
state is MP31 holding NAD+ in the matrix: while held, that NAD+ is not
available to any matrix NAD+-dependent dehydrogenase. The substrate
that responds in this cell is therefore matrix NAD+ itself and, through
it, the matrix aldehyde oxidation of l03_oxidation and the twenty-odd
other routes that draw on matrix_nad_plus, among them complex I, the
branched-chain and pyruvate dehydrogenase routes, ME2, BDH1 and SIRT4.
The lactate-to-pyruvate step the paper measures is not represented,
because every LDH isozyme in this cell (l03_ldha, l03_ldhb, l03_ldh2,
l03_ldh3, l06_ldh4) is cytosolic and uses cytosolic lactate, pyruvate
and NAD+; so the competition is implemented as removal of matrix NAD+
from the shared pool, and the mitochondrial LDH reaction is absent here,
not zero. Only the ordinary metabolic mechanism is implemented: the
gliomagenesis, tumour-suppression and recombinant-peptide results of
that paper are outside this cell and are not modelled.

Reuse and what another component sees. MP31 is not supplied by an
effective rate: it comes off the same PTEN transcript the cell already
carries, pten_mrna of l06_vapa, through a second Translation on the
shared free ribosome pool, so the uORF route and the main PTEN open
reading frame of l06_mir137 compete for ribosomes and respond together
to the miR-21, miR-106, miR-17 and miR-137 occupancy already modelled on
that message. Downstream, matrix NAD+ held by MP31 leaves the pool its
other consumers draw on, and that pool now carries the allocation policy
it was missing, added in its owner l03_oxidation.

Measured in the source: that the PTEN uORF encodes MP31, that MP31 acts
in mitochondria, that it competes with mitochondrial LDH for NAD+, and
that losing the mouse homolog raises lactate consumption, lactate
production and oxidative phosphorylation. Not in it: any affinity, rate,
stoichiometry, or the relative initiation efficiency of the uORF against
the main open reading frame. Assumed: one NAD+ per micropeptide, the
unit-scale 1/(U T) association and 2 T residence used for assumed
partners throughout this cell, a 1 T import step standing for
translation-coupled mitochondrial targeting, a 20 T matrix lifetime, and
the default Translation loading, which makes uORF and main-ORF
initiation equal as the transparent reference case rather than a claim.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l06_vapa as targets, translation as tr
from runs.contributions.l03_oxidation import nad
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MicropeptideImport(Component):
    source = (
        "Assumed. Borrow the 1 T transit used for the other single-step "
        "compartment moves here. Lumps targeting, translocation and any "
        "presequence processing; the source gives no import kinetics and "
        "does not say whether import is co-translational."
    )
    made: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    enter = flow(source=made, target=inside, rate=entry * made, publish_total=True)


class MatrixNadSequestration(Component):
    source = (
        "PMID 33406399: MP31 competes with mitochondrial LDH for NAD+. "
        "Direction only; no affinity or rate is given. Assume one NAD+ "
        "per micropeptide, 1/(U T) association and 0.5/T release, the "
        "unit scale and 2 T residence used for assumed partners here. "
        "The pair absorbs the unmodelled mitochondrial LDH reaction, so "
        "what is represented is the withdrawal of matrix NAD+ from the "
        "shared pool rather than a lactate flux. No NADH is formed: this "
        "is binding, not a redox step, and the micropeptide is returned "
        "intact with its NAD+ on release."
    )
    factor: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * factor * cofactor,
                 per_cycle=[move(1, factor, held), spend(1, cofactor)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, factor), form(1, cofactor)])


made = cell.stock(cytosol, "new_mldhr", U)
engaged = cell.stock(cytosol, "mldhr_uorf_ribosomes", U)
inside = cell.stock(matrix, "matrix_mldhr", U)
held = cell.stock(matrix, "mldhr_matrix_nad_plus", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=targets.pten_message, free=tr.free, engaged=engaged,
                   product=made).named("translate_mldhr_uorf"),
    MicropeptideImport(made=made, inside=inside).named("l12_mldhr_import"),
    MatrixNadSequestration(factor=inside, cofactor=nad, held=held).named("l12_mldhr_nad_capture"),
    Access(pool=inside).named("l12_matrix_mldhr_access"),
    Access(pool=held).named("l12_mldhr_nad_access"),
    degradation(inside, 0.05 / T, source=(
        "Assume a 20 T matrix lifetime, the convention for the other "
        "unsupplied factors here. No measured MP31 half-life exists, and "
        "the LDHA hepatocyte figures of PMID 29449567 belong to a "
        "different protein. NAD+-bound micropeptide is protected."
    )),
)
# A Translation already makes this protein, so no synthesis is added.
# pten_mrna keeps its one policy in l06_vapa and matrix_nad_plus now
# carries one in l03_oxidation, its owner. Neither is duplicated here.
# Compare matrix NAD+, aldehyde oxidation and new PTEN protein across
# uORF initiation at fixed transcript, and across miR-137 occupancy.
start: dict[Stock, Quantity] = {s: 0 * U for s in (made, engaged, inside, held)}
