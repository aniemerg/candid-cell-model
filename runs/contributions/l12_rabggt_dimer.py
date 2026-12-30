"""RABGGTA and RABGGTB assemble Rab geranylgeranyltransferase, and it
draws on the same GGPP the other prenyl routes spend.

Source record, read as data. R-HSA-8870461 (Reactome human release 99,
"RAB geranylgeranylation"): RABGGTA Q92696 and RABGGTB P53611 are outputs
of the binding, with PTP4A2 Q12974 in a regulatory role; event references
PMID:18532927, PMID:25341920, PMID:19603039, PMID:11447212. The record
names a two-subunit product and no rate, affinity or client, so the
binding and the subunit that limits it are what is coded here, and the
PTP4A2 regulation is left to the sibling reaction R-HSA-8870457, which
this slot held for lack of a resolved consequence.

Which free partner becomes limiting, and what sees the change. The alpha
subunit RABGGTA is shared with farnesyltransferase in the wider literature
while RABGGTB is the beta subunit unique to this enzyme, so the free beta
cohort is modelled as the limiting one: it is the only subunit that
assembly removes from a pool nothing else refills here, and the same beta
subunit is the one PTP4A2 is recorded as binding. What sees the change is
two steps away: the assembled heterodimer is the only route in this cell
that prenylates a Rab, and it takes its lipid from `ggpp`, the shared
donor owned by l05_ggtase. Every geranylgeranyl group it transfers is one
the GGTase-I route to RhoA in l05_ggtase, the GGTase-III route to YKT6 in
l11_ykt6, the MRAS chain in l12_mras_prenylation and l03_nudt18 cannot
have. Raising RABGGTB therefore lowers membrane RhoA through a stock, not
through a coefficient, and the pyrophosphate released joins the shared PPi
pool of l05_dtd1.

Stoichiometry. Two geranylgeranyl groups go onto the two C-terminal
cysteines of a Rab, so two GGPP are spent and two PPi released per client
prenylated (Farnsworth, Seabra, Brown, Goldstein and Gelb, PNAS 1994, on
Rab1a and Rab3a doubly modified by purified rat GGTase-II). This is the
one quantity the record itself does not give that the biology fixes
firmly, and it is coded exactly.

Units and provenance.

Measured, in vitro, borrowed and not converted: GGTase-II turns over
slowly for a prenyltransferase, order 0.1 s^-1, with the second transfer
slower than the first, and it binds GGPP tightly, with a Km far below
cellular GGPP (Seabra and colleagues on purified rat and human enzyme;
reviewed in Leung, Baron and Seabra, J Lipid Res 2006). The shape that
follows - an enzyme kept saturated in its donor and limited by client and
by its own abundance - is what is coded; the numbers are not.

Assumed, and replaceable: this cell has no seconds-per-T or
copies-per-U conversion, so assembly borrows the 1/(U T) two-body
encounter used throughout this cell and the catalytic step the 1/(U T)
scale of the GGTase-I prenylation in l05_ggtase, so a revision there
reaches this route too. Subunit supply and loss are effective: neither
RABGGTA nor RABGGTB has a transcript in this cell, so each gets one
synthesis in U/T and one first-order degradation in 1/T from
runs.protein_turnover, as runs.methylation does, and those absorb
transcription, translation and folding together. The heterodimer itself
gets no separate supply or loss: it exists only as the product of the
binding coded here, which is the point of the record, and its only exit is
the catalytic cycle retaining it.

Not coded, and missing rather than zero. The Rab escort protein
REP-1/CHM, which must present an unprenylated Rab to this enzyme before
transfer, has no owner in this cell, so the client pool here stands for
Rab already presented; a REP module would insert itself between the two.
The single-versus-double transfer substeps, the release of the prenylated
Rab to GDI, and the PTP4A2 regulation of the beta subunit are all absent.
The client pool is a generic unprenylated Rab C-terminal cysteine pair
because the record names no specific Rab, and a named client such as the
RAB15 of l01_rab15 would replace it without changing the chemistry.

Illustrative comparison, not a prediction. Hold GGPP supply at the
l12_ggps1 input and raise RABGGTB from zero: compare assembled heterodimer,
prenylated client, free GGPP, and membrane RhoA from l05_ggtase, which
competes for the same donor. Implemented and parse-checked only: not
imported, compiled or exercised in any run.

PMIDs beyond those quoted from the source record were not looked up in this
offline run; author, year and journal are given instead so each can be
resolved and replaced.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs import expression_sources
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_ggtase import ggpp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SubunitAssembly(Component):
    source = (
        "R-HSA-8870461 gives a two-subunit product and no rate or "
        "affinity. Borrow the 1/(U T) two-body encounter this cell uses "
        "for protein pairs. Both subunits are retained in the dimer, so "
        "nothing is destroyed; the free beta cohort is what the assembly "
        "takes out of circulation."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * alpha * beta,
        per_cycle=[move(1, beta, dimer), spend(1, alpha)],
        publish_extent=True,
    )


class RabPrenylation(Component):
    source = (
        "Two geranylgeranyl groups per Rab, onto two C-terminal cysteines "
        "(Farnsworth et al., PNAS 1994). Enzyme retained. The donor is the "
        "shared GGPP of l05_ggtase, which carries the one allocation "
        "policy for it; the pyrophosphate joins the shared PPi of "
        "l05_dtd1. Rate coefficient borrowed from the GGTase-I "
        "prenylation in l05_ggtase so the two routes stay comparable; the "
        "measured enzyme is slower per second than GGTase-I and this cell "
        "cannot yet express that difference."
    )
    dimer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    prenylate = cycle(
        rate=transfer * dimer * client,
        per_cycle=[spend(2, donor), spend(1, client), form(1, product), form(2, released)],
        publish_extent=True,
    )


# Owned here: both free subunits, the heterodimer, the client and the
# prenylated product. GGPP keeps its declaration, starting amount and its
# single allocation policy in l05_ggtase; PPi keeps its own in l05_dtd1.
alpha, beta, dimer, client, product = (cell.stock(cytosol, name, U) for name in (
    "free_rabggta", "free_rabggtb", "active_ggtase_ii",
    "unprenylated_rab_cys_pair", "geranylgeranylated_rab",
))
parts: tuple[Component, ...] = (
    SubunitAssembly(alpha=alpha, beta=beta, dimer=dimer).named("l12_rabggt_assembly"),
    RabPrenylation(dimer=dimer, donor=ggpp, client=client, product=product,
                   released=ppi).named("l12_rabggt_transfer"),
    # Both free subunit pools are spent by assembly and by their own loss,
    # so each needs the one policy its owner carries.
    Access(pool=alpha).named("l12_free_rabggta_access"),
    Access(pool=beta).named("l12_free_rabggtb_access"),
    synthesis(alpha, 0.1 * U / T, source="Effective RABGGTA supply, matched to its loss at 1 U."),
    degradation(alpha, 0.1 / T, source="Assumed 10 T subunit lifetime, as the GGTase-I enzyme."),
    synthesis(beta, 0 * U / T, source="Optional RABGGTB supply, raised by the comparison."),
    degradation(beta, 0.1 / T, source="Assumed 10 T subunit lifetime, as the alpha subunit."),
)
# Count one beta subunit across free and dimer, one alpha the same way, and
# two GGPP equivalents plus two PPi per prenylated Rab. Transferred lipid is
# twice the prenylated client.
# The client pool starts empty: l12_chm_rep now fills it by REP capture
# from its own free Rab cohort, so a standing client here would be Rab
# counted twice.
start: dict[Stock, Quantity] = {
    alpha: 1 * U, beta: 0 * U, dimer: 0 * U, client: 0 * U, product: 0 * U,
}


# RABGGTA (UniProt Q92696, RHEA:21240) supplies the cytosol pool read by SubunitAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RABGGTA", alpha, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
