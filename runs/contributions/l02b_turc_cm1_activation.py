"""The MZT2 module on the GCP N-terminal extensions is what lets CM1
reach the ring, and a CM1-loaded ring releases its luminal actin and
nucleates faster. CDK5RAP2 is the regulator, soluble tubulin responds.

The state, the regulator and the substrate the assignment asks for.
Measured, Serna 2024 Dev Cell 59:3175 (PMID 39321809, cryo-EM of human
gamma-TuRC): several CM1 dimers bind five sites on the outside of the
gamma-TuRC cone, and that binding depends on regulatory modules formed
by MZT2 together with the N-terminal extensions of the GCP subunits.
CM1 binding favours microtubule-like conformations of the ring and
releases the luminal actin that the non-activated complex carries. So
the state is the assembled ring carrying its MZT2:GCP N-terminal
module, the regulator whose activity it controls is the CM1 protein
CDK5RAP2, and the substrate that responds is the soluble
alpha/beta-tubulin dimer pool, with the luminal actin released
alongside.

Already present, and what is new. runs.contributions.l01_tubgcp3 pairs
GCP2 with GCP3 for the small complex, runs.contributions.l12_turc_bridge
reserves the MZT1, MZT2A/B and luminal actin set, and
runs.contributions.l01_tubgcp5 builds the GCP4/5/6 core and releases
fourteen ring-associated gamma equivalents per ring.
runs.contributions.l12_lrrk1 marks CDK5RAP2 and recruits it to such a
ring, and runs.contributions.l01_cdk5rap2 adds NME7 to that ring. What
no module has is the activation itself: l12_lrrk1 instantiates its
RingActivation with gain 1 and l01_cdk5rap2 says in so many words that
it assumes "no multiplicative extra CDK5RAP2 activation". PMID 39321809
is the evidence that CM1 does activate, so that gain of one is the
approximation this module replaces, and l12_turc_bridge's own note that
it ignores late actin exit is the second gap it fills.

What changes over time: a CDK5RAP2-recruited ring takes up further CM1
and switches into the activated, actin-released state, which then
nucleates at a raised per-ring rate.

What another component sees, by stock:

* runs.contributions.l12_lrrk1 owns phospho_cdk5rap2_gamma_ring and
  phospho_cdk5rap2. Rings that activate stop contributing to that
  module's own basal nucleation flow and stop being available to the
  NME7 docking in l01_cdk5rap2, and each activation spends one more
  marked CDK5RAP2 from the pool its RingActivation already allocates.
  So CDK5RAP2 supply, not ring supply, is what limits activation.
* runs.contributions.l06_ift74 owns the soluble and polymer tubulin
  pools and the allocation policy on the soluble pool. Activated rings
  draw on it alongside every other nucleator, so raising activation
  raises polymer and lowers soluble dimers for the ciliary transit,
  NME7 and basal routes.

Why the released actin is counted separately. The record has the ring
release one luminal actin on activation. l12_turc_bridge debits one
ACTB per accessory set and does not carry it through the loaded and
assembled states, and l05_brsk1 starts its recruitable gamma pool at
1 U outright, so a ring here need never have had an accessory set
behind it. Crediting the shared ACTB monomer pool would therefore mint
actin in the default cell. The release is counted into its own stock
instead, which is a stated unknown destination rather than zero:
closing it means having l12_turc_bridge and l01_tubgcp5 carry the
luminal actin through to the assembled ring, and then this credit can
go to the shared pool. That is the one thing to fix next here.

What the lumping absorbs. The record puts five CM1 sites on the cone
and has CM1 bind as dimers. This cell counts one CDK5RAP2 unit per
recruited ring, so one further engagement stands for completing that
set, and the factor of two between dimers and chains is not resolved.
The MZT2:GCP N-terminal module is present inside the ring by
construction, through l12_turc_bridge and l01_tubgcp3, rather than as
its own stock, so the loading step stands for its occupancy too;
resolving it would need those two files to carry the GCP N-terminal
extension explicitly. TUBGCP3 is 4.04e4 total copies per primary human
hepatocyte (Niu 2022, PMID 35579278, EV2 Tab3 row 8026), already cited
in l01_tubgcp3 and still not a mapping to U.

Conditional on the relevant cell state: activation needs the mitotic
PLK1/CDK1/LRRK1-primed CDK5RAP2 pulse of l12_lrrk1, which is zero in
the default cell, so nothing activates without it.

Suggested comparison, once runs are enabled again: at a fixed gamma
pulse vary centrosomal CDK5RAP2 and read activated rings, polymer and
soluble dimers against the basal gain-1 route, then repeat with NME7
supplied to see the two ring fates compete. Nothing here predicts a
spindle or a nucleation rate in vivo.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_brsk1 import capture
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l12_lrrk1 import bound, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cm1TemplateActivation(Component):
    """Further CM1 switches the ring on, releasing one luminal actin."""

    source = (
        "Measured, PMID 39321809 (Serna 2024 Dev Cell 59:3175, cryo-EM "
        "of purified human gamma-TuRC with CDK5RAP2 CM1): CM1 dimers "
        "occupy five outer sites, occupancy depends on the MZT2 plus "
        "GCP N-terminal regulatory modules, CM1 favours microtubule-"
        "like ring conformations, and the luminal actin leaves. No "
        "rate, affinity or fold-change is given there, so none is "
        "taken. Borrowed: 1/(U T) loading at unit CM1, the same scale "
        "l12_lrrk1 and l01_nme7 use for ring contacts, so this step is "
        "on the same footing as the recruitment it follows. Borrowed: "
        "the 2.5 relative nucleation gain of l01_nme7 (PMC8325954, a "
        "different activator and assay, used there as a sensitivity "
        "case), applied here as the CM1 activation factor. Published "
        "gamma-TuNA stimulation is in the low single-digit fold range "
        "as recalled, not re-read here, so 2.5 sits in that range; it "
        "is the first number in this module to replace with a measured "
        "one. Assumed: activation is one-way. The record describes a "
        "conformational switch with actin release and no reloading of "
        "luminal actin, and no module in this cell takes a ring apart, "
        "so the activated state has no exit, exactly as the recruited "
        "ring it comes from has none. Borrowed: fourteen gamma "
        "equivalents per ring (PMID 38609661) and the l05_brsk1 "
        "per-gamma capture coefficient, both as l01_nme7, l12_lrrk1 "
        "and l01_cdk5rap2 use them, so only the gain differs. The ring "
        "is retained through every nucleation event and the nucleotide "
        "state of tubulin stays buffered as elsewhere in this route."
    )
    ring: Stock = reads_amount(U)
    cm1: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2.5, nonnegative=True)
    activate = cycle(
        rate=loading * ring * cm1,
        per_cycle=[move(1, ring, activated), spend(1, cm1), form(1, actin)],
        publish_extent=True,
    )
    grow = flow(
        source=dimers, target=lattice,
        rate=capture.gain * 14 * activated * gain * dimers,
        publish_total=True,
    )


# Owned here: the activated ring and the released luminal actin counter.
# The recruited ring and the marked CDK5RAP2 keep their owner l12_lrrk1
# and its allocation policies, the tubulin pools keep l06_ift74 and its
# policy, and the per-gamma capture coefficient stays with l05_brsk1. No
# synthesis or degradation is declared for either stock: CDK5RAP2 supply
# and loss stay with l12_lrrk1, and nothing in this cell disassembles a
# gamma-TuRC. Both start at zero as a stated condition, not an unknown.
activated = cell.stock(cytosol, "cm1_activated_gamma_ring", U)
released = cell.stock(cytosol, "turc_released_luminal_actin", U)
parts: tuple[Component, ...] = (
    # Neither stock declared here is ever spent: the activated ring is
    # read as a catalyst and the released actin only accumulates, so
    # neither needs an allocation policy. The pools this module does
    # spend, the recruited ring, the marked CDK5RAP2 and the soluble
    # dimers, all carry their owners' policies already.
    Cm1TemplateActivation(ring=bound, cm1=marked, activated=activated, actin=released,
                          dimers=soluble, lattice=polymer).named("l02b_turc_cm1_activation"),
)
start: dict[Stock, Quantity] = {activated: 0 * U, released: 0 * U}
