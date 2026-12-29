"""KIF5A carries PSD-95 out to the dendrites, so the pool every
synaptic contact draws on finally has a motor- and ATP-dependent source.

The step behind the signed edge. The edge establishes nothing, so the
cited record was read. Measured, Yoo 2019 Mol Brain 12:97 (PMID
31753031, in vitro and in vivo assays): KIF5 associates with PSD-95,
the association needs the C-terminal tail of KIF5A and the third PDZ
domain of PSD-95, a KIF5A construct lacking the N-terminal motor domain
lowers dendritic PSD-95, and a construct that disrupts the PDZ3
interaction lowers both dendritic PSD-95 and dendritic GluA1. The
association is dose-dependent on Staufen. So the physiological step is
motor-driven dendritic transport of PSD-95 through a direct PDZ3
contact, and the direction of dependence matches this edge's sign:
dendritic PSD-95 depends on KIF5.

What is new. runs.contributions.l12_scribble declares the PSD-95 pool
and starts it at 1 U with no producer and no loss, so every contact
that draws on it, among them l01_grin2a_dlg4, l08_dlg4, l01_nlgn1_dlg4,
l02_nlgn3_dlg4, l06_lrrtm2_dlg4, l01_syngap1_dlg4, l01_cript_dlg4,
l12_salm_dlg4, l12b_mpp2_dlg4 and the MLK2 anchoring in
l02b_dlg4_mlk2, has been working from a fixed cohort. This module gives
that pool a route in. runs.contributions.l01_kif5a already carries the
KIF5A motor and ships GABA-A pentamers with GABARAP; this is a second
cargo on the same motor, so the two now compete for it through the
allocation that file declares.

What changes over time: an undelivered somatic PSD-95 pool is supplied
and lost, loads onto a free KIF5A dimer, and the carrier steps out and
releases the PSD-95 into the shared dendritic pool, spending one ATP
and returning the motor.

What another component sees, by stock:

* runs.contributions.l01_kif5a owns the active KIF5A dimers and their
  allocation. Every motor carrying PSD-95 is one not carrying a
  GABA-A pentamer, so raising somatic PSD-95 lowers surface GABA-A
  delivery there and, through it, the chloride passage that module
  compares. The motor is returned on delivery, so it is recycled.
* runs.contributions.l12_scribble owns the PSD-95 pool. It now grows
  with transport instead of being fixed, so the LLGL2 complex there and
  every receptor and adaptor contact listed above respond to KIF5A and
  to ATP. Nothing is spent from that pool here, so no policy of its own
  is touched; its lack of one is a known gap named in l02b_dlg4_mlk2
  and still belongs to its owner.
* runs.contributions.l10_exchange owns ATP and ADP and the policy on
  ATP, and runs.contributions.l10_nak the phosphate pool, so a step
  costs what the other motor routes in this cell cost.
* The downstream partner change the assignment asks for is reached
  through that pool: more delivered PSD-95 means more NR2B retained at
  the postsynaptic density in l08_dlg4, less of it recycled away, and
  more PSD-95 available to every other contact.

What is left out, and why. The record's GluA1 co-transport is not
built. runs.contributions.l08_gria1 owns GluA1's surface, endosomal and
PRRT1-bound states and the sorting allocation between them, so adding a
second delivery route into that cycle would change its balance rather
than add to it, and the record does not resolve whether GluA1 rides on
the same motor or follows the PSD-95 it binds. That is the next step
here. Staufen is also left out: the record reports a dose dependence,
not a mechanism, and the cell has no Staufen stock, so inventing one to
carry a dose effect would be a worse approximation than leaving the
loading rate unmodulated and saying so. The PDZ3 contact is modelled as
a direct motor-to-cargo contact with no adaptor, which is what the
record shows, so unlike the GABARAP routes in l01_kif5a this one spends
no adaptor.

Reconciling the two reported locations. KIF5A is annotated to the
cytoplasm and perinuclear region and PSD-95 to the cell membrane, which
is the transport problem itself: loading happens on the soma-side pool
declared here and the delivered PSD-95 joins the pool the membrane
contacts draw on. As elsewhere in this cell, the cytosol subject
indexes both ends of the trip rather than a separate compartment.

Conditional on the relevant state: nothing runs without somatic PSD-95
and free KIF5A dimers, both zero by default, so the reference cell is
unchanged and keeps l12_scribble's fixed 1 U pool.

Suggested comparison, once runs are enabled again: supply somatic
PSD-95 and the neuronal motor pulse, then read delivered PSD-95, NR2B
retention and surface GABA-A with the motor halved, which should trade
the two cargoes against each other. Nothing here predicts a dendritic
PSD-95 concentration or a synaptic strength.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif5a import motor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pdz3Transport(Component):
    """One PSD-95 per KIF5A dimer, released into the dendritic pool."""

    source = (
        "Measured, PMID 31753031: KIF5 associates with PSD-95 through "
        "the KIF5A C-terminal tail and PSD-95 PDZ3, a motor-domain "
        "deletion lowers dendritic PSD-95, and disrupting PDZ3 lowers "
        "it too. Direction and requirement only, from constructs and "
        "association assays, so no affinity, stoichiometry or rate is "
        "taken. Assumed: one PSD-95 per motor dimer, the one-cargo-per-"
        "carrier convention l01_kif5a already uses. Borrowed from that "
        "module's ReceptorTransit, so the two cargoes ride on the same "
        "terms: 1/(U T) loading at unit inputs, here without the "
        "adaptor factor because the record makes this contact direct, "
        "1/(U T) stepping, and one effective plus-end step per carrier "
        "that absorbs post-Golgi loading, later transit and release. "
        "One ATP per step with ADP and phosphate returned, and the "
        "cargo assumed to stay attached when ATP is short, exactly as "
        "stated there. Not represented: the Staufen dose dependence the "
        "record reports, and the GluA1 that travels with PSD-95; what "
        "the single loading coefficient absorbs is both of those and "
        "any regulation of the PDZ3 contact."
    )
    kinesin: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    stepping = parameter(1 / (U * T), nonnegative=True)
    load = cycle(
        rate=loading * kinesin * waiting,
        per_cycle=[move(1, waiting, carrier), spend(1, kinesin)],
        publish_extent=True,
    )
    step = cycle(
        rate=stepping * carrier * atp,
        per_cycle=[spend(1, carrier), form(1, delivered), form(1, kinesin),
                   move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


# Owned here: the undelivered somatic pool and the carrier. The motor
# and its allocation stay with l01_kif5a, the delivered PSD-95 pool with
# l12_scribble, ATP with l10_exchange and phosphate with l10_nak. No
# synthesis or degradation is declared for the delivered pool: that is
# l12_scribble's, which keeps it as a fixed cohort, and this module adds
# to it by transport rather than by a second supply term. Zero starting
# amounts are stated conditions, not unknowns.
somatic = cell.stock(cytosol, "somatic_dlg4", U)
carrier = cell.stock(cytosol, "kif5a_dlg4_carrier", U)
parts: tuple[Component, ...] = (
    # Two claims fall on the somatic pool, loading and its own loss, so
    # it gets the one ceiling of its owner. The carrier is spent by one
    # cycle only and needs no policy.
    Access(pool=somatic).named("l02b_somatic_dlg4_access"),
    Pdz3Transport(kinesin=motor, waiting=somatic, carrier=carrier, delivered=dlg4,
                  atp=atp_c, adp=adp_c, pi=phosphate_c).named("l02b_kif5a_dlg4_transport"),
    synthesis(somatic, 0 * U / T,
              source="No DLG4 translation in the cell yet. Optional somatic cohort awaiting "
                     "transport; this is the ceiling on the route, so a run that wants delivered "
                     "PSD-95 sets it. Zero by default keeps the reference cell unchanged."),
    degradation(somatic, 0.05 / T,
                source="No measured DLG4 half-life taken. Borrow the 20 T free lifetime l01_kif5a "
                       "uses for its own free motor and l12_clasp2 for free scaffolds. Loaded and "
                       "delivered PSD-95 is not retired here; l12_scribble owns the delivered "
                       "pool and declares no loss for it."),
)
# One PSD-95 is counted across the somatic pool, the carrier and the
# delivered pool with everything l12_scribble's contacts hold; one KIF5A
# dimer in each carrier until the step returns it.
start: dict[Stock, Quantity] = {somatic: 0 * U, carrier: 0 * U}
