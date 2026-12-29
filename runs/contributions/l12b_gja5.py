"""Separate getting connexin 40 to the surface from coupling once it is there.

P36382 (GJA5, connexin 40), GO:0086076 gap junction channel activity in
atrial cardiac muscle cell to AV node cell electrical coupling, IMP from
PMID 16790700 (Gollob et al. 2006, N Engl J Med 354:2677-2688). That
study sequenced GJA5 from resected cardiac tissue and from lymphocytes
of fifteen patients with idiopathic atrial fibrillation, found four
heterozygous missense variants, three of them present in heart tissue
only, and expressed them in a gap-junction-deficient cell line. What it
measured there is the point for this cell: the variants fell into two
separable classes, impaired intracellular transport of the protein, or
reduced intercellular electrical coupling once it reached the surface.

The distinct step still missing. l01_gjc2 already couples this cell to
an adjacent cytoplasm through a connexin contact and moves potassium
down its difference, so the coupling activity itself is present and is
not reimplemented: that module's docking, separation and transfer are
reused here unchanged by subclass, and a revision to any of its three
rates reaches this junction too. What it has no counterpart for is the
first of the two defect classes. Its hemichannels appear already at the
surface, so delivery and coupling cannot be varied apart. This module
adds the delivery step: an internal pool of assembled connexons that
reaches the surface first-order, so a run can lower transport while
leaving coupling intact, or the reverse, which is exactly the
distinction the study drew.

Which pool moves, from where to where, and what uses it. The cargo is
the cytosolic potassium of l10_nak, and the destination is the adjacent
cytoplasmic potassium of l01_gjc2, which that module describes as
adjacent cytoplasm and keeps separate from extracellular potassium.
Transfer is bidirectional and driven by the difference, so the sum
across the two cells is conserved and nothing is created at either end.
At the destination the potassium is the neighbour's, and in this cell
what uses the change is the Na/K pump of l10_nak and every
cotransporter indexed on the same cytosolic pool: draining potassium
into a coupled neighbour leaves less for them, and taking it in leaves
more. The two contacts share that one adjacent pool deliberately rather
than each declaring its own, so they interact; a real cell would not
make both of these contacts, and a run should supply one.

What the junction does not claim. No AV node cell, no conduction
velocity and no transjunctional voltage: the GO annotation names the
coupling, and the study measured coupling in a cell line, not tissue
conduction. The intercalated disc of the companion annotation
(GO:0014704, IDA, same study) is not modeled as a compartment; the
surface pool is indexed on the cytosol interface, as l10_nak and
l01_gjc2 both do for their external pools. Potassium stands in for the
whole nonselective junctional current, which is what l01_gjc2 assumes
and states; the study measured no ion selectivity, so none is claimed.
Cx40 and Cx43 heteromeric channels are real but were not examined
there, so the junction here is Cx40 on both sides and the GJA1 pools of
l11_gja1 and l01_foxj2_gja1 are untouched.

Units and provenance. Measured: the two classes of defect, transport
and coupling, in a gap-junction-deficient line (PMID 16790700); the
atrial selectivity of the protein, from the same record's background.
Borrowed: 1/(U T) docking, 0.25/T separation and the 0.5/(U T)
difference-driven transfer from l01_gjc2, reused by subclass; two uses
per T for a shared pool from l09_turnover; the 10 T free lifetime
l04_adar2 and l05_rap1a assume for an exposed protein. Assumed: one
connexon per side, a 1 T delivery to the surface, and that only
delivered connexons dock. No conductance is converted to a permeability
and no patient measurement is converted to U or T.

Illustrative comparison, not a prediction. Set the adjacent potassium
away from the cytosolic pool, supply internal connexons and the
neighbour's, and compare the two defect classes: lower the delivery
rate at full connexon supply, then lower the connexon supply at full
delivery, and against both compare junctions formed, the potassium
difference over time and the pump's demand. Implemented and
parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_gjc2 import GlialContact, partner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import potassium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConnexonDelivery(Component):
    source = (
        "PMID 16790700 separates impaired intracellular transport from "
        "impaired coupling, with no rate for either. Lump assembly, "
        "trafficking and insertion into one first-order 1 T step, the "
        "same transit scale the cell uses for other lumped deliveries, "
        "and keep it one-way: retrieval is not modeled, and the "
        "internal pool's own loss stands for everything that never "
        "arrives. This step is what a transport-class variant lowers."
    )
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    insert = flow(source=internal, target=surface, rate=delivery * internal, publish_total=True)


class AtrialContact(GlialContact):
    source = (
        "Reuse the l01_gjc2 contact unchanged for a Cx40 junction: one "
        "preassembled connexon per side, 1/(U T) docking, 0.25/T "
        "separation, and difference-driven transfer at 0.5/(U T) per "
        "junction in either direction, with equal effective volumes, "
        "negligible transjunctional voltage and buffered counterions. "
        "Its two hemichannel inputs take this cell's delivered connexon "
        "and the apposed cell's; both are Cx40 here, since PMID 16790700 "
        "examined no heteromeric channel. Potassium stands in for the "
        "whole nonselective current, as that module states. This step "
        "is what a coupling-class variant lowers, independently of "
        "delivery. No conductance-to-permeability conversion."
    )


internal = cell.stock(cytosol, "internal_cx40_connexons", U)
surface = cell.stock(cytosol, "surface_cx40_connexons", U)
apposed = cell.stock(cytosol, "neighbor_cx40_connexons", U)
joined = cell.stock(cytosol, "cx40_cx40_junctions", U)
states = (internal, surface, apposed, joined)
parts: tuple[Component, ...] = (
    # The internal pool is claimed by delivery and by its own loss, so it
    # takes the one policy of this file. Cytosolic potassium keeps the policy
    # l10_nak holds over it and the adjacent pool keeps the one added to
    # l01_gjc2 by this change; neither gets another here. The surface,
    # apposed and joined pools have one claim apiece.
    Access(pool=internal).named("l12b_internal_cx40_access"),
    ConnexonDelivery(internal=internal, surface=surface).named("l12b_cx40_surface_delivery"),
    AtrialContact(cx47=surface, cx43=apposed, joined=joined, local=potassium_in,
                  partner=partner).named("l12b_cx40_atrial_contact"),
    synthesis(internal, 0 * U / T,
              source="No GJA5 translation in the cell yet. Optional atrial connexon pulse; "
                     "zero unless a run supplies it, which keeps the existing cases unchanged."),
    degradation(internal, 0.1 / T,
                source="No measured Cx40 half-life here. Borrow the 10 T exposed-protein "
                       "lifetime l05_rap1a and l04_adar2 assume. Delivered, docked and "
                       "junctional connexons are not retired."),
)
# Count one connexon of this cell's across internal, surface and junctional
# states, one of the neighbour's across apposed and junctional, and keep the
# sum of cytosolic and adjacent potassium fixed under transfer.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
