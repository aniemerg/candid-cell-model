"""Which step makes PMP22 positive for P0: it takes it out and holds it there.

Q01453 (PMP22) with P25189 (MPZ, protein zero). PMID 10212299 (D'Urso,
Ehrhardt and Müller 1999, J Neurosci; peripheral nerve myelin and
cultured cells) reported a novel association between PMP22 and P0,
beginning in intracellular compartments and continuing at the
membrane. PMID 16189514 (Hasse, Bosse, Hanenberg and Müller 2005, Mol
Cell Neurosci) mapped domain-specific trans-interactions between the
two, that is, contacts made across apposed membranes rather than only
within one.

Where this lands in the cell, and why it is a real gap. l01_mpz builds
the whole MPZ gene route for a myelinating Schwann cell cohort: the
SOX10 and EGR2 enhancer, transcription, message decay, co-translational
entry into the ER and signal peptide removal. It ends there. The
signal-cleaved P0 in the ER has no consumer at all, so the protein is
made and then does nothing, and nothing downstream of MPZ exists to
change. This module supplies the two steps the records describe, which
are exactly the ones missing: PMP22 associates with that P0
intracellularly, the complex reaches the membrane, and there it makes
a trans contact with the apposed membrane's complex. So the positive
effect is delivery and engagement, and the downstream partner that
changes is the adhesion itself, the first thing P0 in this cell has
ever done.

Two assumptions carried openly. The records report the association and
the trans contact but not that PMP22 is required for P0 to leave the
ER, so making exit run only through the complex is the strong reading
and is this module's main assumption; a run can test it by supplying
P0 with no PMP22, which should leave it stuck, which is what the
assumption predicts and what a later record could refute. Second, the
domain specificity of the trans interaction has no counterpart in a
cell that counts whole molecules, so it is recorded and not modeled.

The apposed membrane. The partner's complex is a separate boundary
pool, as this cell does elsewhere for an adjacent cell's material, and
the trans contact itself reuses the TransContact step of l02_nrxn2
unchanged, with one delivered unit per opposing site, a 1/(U T)
hazard and a 2 T residence. Nothing is created on the other side: a
run supplies the apposed pool, and the contact conserves it.

What another component sees. The complex consumes signal-cleaved P0,
so the MPZ route of l01_mpz now drains into something, and anything
that varies SOX10, EGR2 or the shared ribosome and ER channel capacity
that route uses shows up as adhesion. The PMP22 pool declared here is
limiting in the same way: at zero PMP22 the P0 accumulates and no
adhesion forms, and PMP22's own loss sets how much accumulates. The
association and the contact are both reversible, so P0 returns rather
than being consumed, and only the ER-cleaved pool is drawn on, leaving
the earlier states of l01_mpz untouched.

Quantities offered and not used. The hepatocyte MPZ abundance supplied
with this relationship, 9.84e3 copies per cell (PMID 35579278), is not
converted: no ploidy, volume or active fraction is available to map it
to U, and a liver value for a Schwann cell myelin protein is the wrong
tissue entirely. It is recorded so the next author does not have to
find it again.

Units and provenance. Measured: the PMP22:P0 association and its
intracellular start (PMID 10212299); the domain-specific trans
interactions (PMID 16189514). Borrowed: 1/(U T) association and 0.5/T
release, a 2 T dwell, the cell's standard two-body scale, for the
intracellular complex; the whole TransContact step of l02_nrxn2 for
the contact across membranes; a 1 T lumped delivery, the transit scale
the cell uses for its other lumped surface deliveries; a 10 T free
lifetime for PMP22, the scale used for free membrane proteins here.
Assumed: one PMP22 per P0, exit only as the complex, and a 1 T
delivery. No affinity, copy number, myelin thickness or periodicity is
claimed, and no myelination outcome beyond the adhesion is modeled,
because the cell has none to connect to.

Illustrative comparison, not a prediction. With the MPZ route of
l01_mpz supplied and an apposed pool set, give PMP22 at 0, 0.5 and 1 U
and compare ER-cleaved P0, the intracellular complex, surface complex
and trans adhesion; the zero case should strand P0 in the ER. Then
hold PMP22 fixed and vary EGR2 to see the gene route reach the
adhesion. Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_mpz import product as cleaved
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntracellularAssociation(Component):
    source = (
        "PMID 10212299 reports the PMP22:P0 association starting in "
        "intracellular compartments, with no affinity, stoichiometry "
        "or rate. Assume one PMP22 per P0 and borrow the cell's "
        "standard 1/(U T) two-body association with a 2 T dwell. Only "
        "the signal-cleaved ER pool of l01_mpz is drawn on, so the "
        "earlier states of that route are untouched, and both partners "
        "return whole on release."
    )
    partner: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * partner * cleaved,
                 per_cycle=[spend(1, partner), spend(1, cleaved), form(1, pair)],
                 publish_extent=True)
    leave = cycle(rate=off * pair,
                  per_cycle=[spend(1, pair), form(1, partner), form(1, cleaved)])


class SurfaceDelivery(Component):
    source = (
        "PMID 10212299 has the association continuing at the membrane, "
        "so the complex is what arrives there. Lump export, transit and "
        "insertion into one 1 T first-order step, the scale this cell "
        "uses for its other lumped deliveries, and keep it one way: no "
        "retrieval is reported and none is modeled. That exit runs only "
        "through the complex is this module's assumption, not a "
        "measurement."
    )
    pair: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = flow(source=pair, target=surface, rate=transit * pair, publish_total=True)


class MyelinTransContact(TransContact):
    source = (
        "PMID 16189514 reports domain-specific trans-interactions "
        "between PMP22 and P0 across apposed membranes, with no "
        "affinity or rate and no counterpart here for the domains. "
        "Reuse the l02_nrxn2 contact unchanged: one delivered complex "
        "per opposing site, a 1/(U T) hazard and a 2 T residence. The "
        "apposed pool is the other membrane's own material, supplied "
        "by a run and conserved by the contact."
    )


partner = cell.stock(cytosol, "available_pmp22", U)
pair = cell.stock(cytosol, "pmp22_mpz_er", U)
surface = cell.stock(cytosol, "surface_pmp22_mpz", U)
apposed = cell.stock(cytosol, "apposed_pmp22_mpz", U)
adhesion = cell.stock(cytosol, "pmp22_mpz_trans_adhesion", U)
states = (partner, pair, surface, apposed, adhesion)
parts: tuple[Component, ...] = (
    # PMP22 is claimed by the association and by its own loss, and the
    # intracellular complex by that association's release and by delivery, so
    # each takes the one policy of this file. The signal-cleaved P0 of
    # l01_mpz had no claim at all before this and now has exactly one, so it
    # needs none and gains no supply or loss here. The surface, apposed and
    # adhesion pools have one claim apiece.
    Access(pool=partner).named("l12b_available_pmp22_access"),
    Access(pool=pair).named("l12b_pmp22_mpz_er_access"),
    IntracellularAssociation(partner=partner, cleaved=cleaved,
                             pair=pair).named("l12b_pmp22_mpz_association"),
    SurfaceDelivery(pair=pair, surface=surface).named("l12b_pmp22_mpz_delivery"),
    MyelinTransContact(receptor=surface, sites=apposed,
                       occupied=adhesion).named("l12b_pmp22_mpz_trans_contact"),
    synthesis(partner, 0 * U / T,
              source="No PMP22 translation in the cell yet. Optional myelinating Schwann cell "
                     "pulse; zero unless a run supplies it, so existing cases are unchanged."),
    degradation(partner, 0.1 / T,
                source="No measured PMP22 half-life. Borrow the 10 T free lifetime this cell "
                       "uses for free membrane proteins. Complexed and delivered PMP22 is not "
                       "retired, so the association protects it."),
)
# Count one P0 across the ER-cleaved pool of l01_mpz, the intracellular
# complex, the surface complex and the adhesion, one PMP22 across its free
# pool and those same three states, and one apposed unit in each adhesion.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
