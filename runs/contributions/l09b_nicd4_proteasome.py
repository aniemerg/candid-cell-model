"""Proteasomal turnover of ubiquitinated NICD4, against rescue of the
tagged pool.

R-HSA-9604642 (Reactome human release 99, "Proteasome degrades
ubiquitinated NICD4", BlackBoxEvent in the negative regulation of
NOTCH4 signaling branch) names only the destruction step. A
BlackBoxEvent asserts the input and the output, not an equation, so
the rates below are borrowed or assumed and labelled as such.

What this element adds, and what another component sees. The NOTCH4
precursor made by the Translation in l05_notch4 currently has no
consumer: this element takes it through release of the intracellular
domain and into the shared nuclear proteasome. Degrading NICD4
therefore draws on two pools other components already spend: the
charged nuclear ubiquitin donor of l09_polr1a (republished through
l09_spop) and the finite nuclear proteasome capacity of l09_spop,
which DAXX (l09_spop) and NICD1 (l09_aph1a) also queue for. Each
completed cycle hands that slot back, so destruction and reuse of the
protease compete for the same capacity within one run.

The question's competition. The tagged domain has two fates here:
delivery to the protease, and deubiquitination back to the
signalling-competent nuclear pool. Both draw on the same tagged
stock, so the amount of NICD4 available to a downstream consumer is
set by their ratio and not by tagging alone.

Released partners are counted. Cleavage leaves a membrane remnant;
tagging returns the ligase intact (the HECT enzyme is a catalyst, not
a substrate, here); processing returns the proteasome slot and counts
peptide material in parent equivalents. Ubiquitin released by the
rescue arm is deliberately NOT credited back to the charged donor
pool: recharging needs E1, E2 and ATP, which this element does not
own. That is a known leak of this element, not a claim that the
ubiquitin is destroyed.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import (Component, Quantity, Stock, T, U, cycle, flow, form,
                       parameter, reads_amount, spend)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_notch4 import protein as er_precursor
from runs.contributions.l09_aph1a import enzyme as secretase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DomainRelease(Component):
    """Maturation, shedding and S3 cleavage of NOTCH4.

    `mature` lumps furin S1 cleavage, Golgi transit, surface delivery
    and ligand-triggered ADAM S2 shedding into one first-order step
    with a borrowed 1 T mean transit (the same maturation and export
    scale l05_notch4 borrows from NOTCH1). It absorbs ligand identity
    and occupancy: nothing here makes shedding conditional on a
    ligand stock, so the stub cohort is a supply, not a prediction of
    how much receptor a given ligand field would shed.

    `cut` is the one step with an explicit catalyst. S3 cleavage of
    all four NOTCH paralogues runs through presenilin/gamma-secretase,
    so the active APH1A-containing secretase assembled in l09_aph1a is
    read here and retained, with its cleavage coefficient borrowed
    from the NOTCH1 release element in that file (1 per U per T at
    unit enzyme and stub). The remnant is the membrane-retained
    fragment left behind; it is counted and not consumed further.
    """

    source = __doc__
    precursor: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    import_rate = parameter(1 / T, nonnegative=True)
    mature = flow(source=precursor, target=stub, rate=transit * precursor)
    cut = cycle(rate=cleavage * enzyme * stub,
                per_cycle=[spend(1, stub), form(1, remnant), form(1, domain)],
                publish_extent=True)
    enter = flow(source=domain, target=nuclear, rate=import_rate * domain)


class Nicd4Commitment(Recognition):
    """Ubiquitin transfer to nuclear NICD4 by a pooled HECT ligase.

    R-HSA-9604642 gives the destruction step; the Reactome branch it
    sits in assigns the preceding transfer to NEDD4-family HECT
    ligases (NEDD4/ITCH), which engage NOTCH receptors through their
    WW domains. The identity is borrowed from that branch and the
    paralogues are pooled into one set of competent nuclear ligase
    equivalents: this element does not resolve which paralogue acts,
    and treats the split as unknown rather than zero.

    Docking, escape and transfer coefficients are borrowed unchanged
    from the l09_fem1a Recognition element (1 per U per T encounter,
    0.5 per T escape, 1 per U per T transfer), so chain length,
    multivalency and the number of transfers per commitment are all
    absorbed into one coefficient. The ligase is spent on docking and
    returned on escape or transfer, so it is retained across cycles.
    """

    source = __doc__


class TaggedRescue(Component):
    """Deubiquitination of tagged NICD4, competing with destruction.

    Nuclear deubiquitinases reverse ubiquitination of NOTCH
    intracellular domains before the protease commits, which is why
    the tagged pool is a branch point and not a one-way queue. No
    nuclear DUB stock is modelled, so `rescue` is an effective
    first-order rate that absorbs DUB abundance, affinity and
    processivity; 0.25 per T (4 T mean residence of the tagged pool)
    is assumed, not measured, and is the first number to replace when
    a DUB is given its own stock. Setting it to zero recovers the
    pure destruction case, which is the comparison this element is
    built for.
    """

    source = __doc__
    tagged: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    rescue = parameter(0.25 / T, nonnegative=True)
    revert = flow(source=tagged, target=restored, rate=rescue * tagged)


stub = cell.stock(cytosol, "notch4_s2_stub", U)
remnant = cell.stock(cytosol, "notch4_membrane_remnant", U)
domain = cell.stock(cytosol, "released_nicd4", U)
nuclear = cell.stock(nucleus, "nuclear_nicd4", U)
ligase = cell.stock(nucleus, "nedd4_family_hect_sets", U)
held = cell.stock(nucleus, "nedd4_nicd4", U)
tagged = cell.stock(nucleus, "tagged_nicd4", U)
busy = cell.stock(nucleus, "proteasome_nicd4", U)
products = cell.stock(nucleus, "nicd4_peptide_equivalents", U)
release = DomainRelease(precursor=er_precursor, stub=stub, enzyme=secretase,
                        remnant=remnant, domain=domain, nuclear=nuclear)
parts: tuple[Component, ...] = (
    release.named("l09b_nicd4_release"),
    # The ligase set is spent by docking here and by its own loss, so its
    # one shared policy sits with the declaration above.
    Access(pool=ligase).named("l09b_nedd4_sets_access"),
    synthesis(ligase, 0.05 * U / T,
              source="Borrow the l09_fem1a steady assembly for a 0.5 U idle ligase. "
                     "No NEDD4/ITCH Translation exists in this cell, so this stands in "
                     "for transcription, translation and nuclear entry together."),
    degradation(ligase, 0.1 / T,
                source="Borrow the 10 T free-ligase lifetime used for nuclear SCF in l09_fem1a."),
    Nicd4Commitment(free=ligase, client=nuclear, complexed=held,
                    donor=nuclear_donor, tagged=tagged).named("l09b_tag_nicd4"),
    TaggedRescue(tagged=tagged, restored=nuclear).named("l09b_nicd4_rescue"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("l09b_deliver_nicd4"),
    Process(bound=busy, free=nuclear_slots, products=products).named("l09b_process_nicd4"),
)
# Illustrative start: every NICD4 species empty, so the whole chain is fed
# by the NOTCH4 precursor already made in l05_notch4, and one idle pool of
# ligase sets matched to the 0.05 U/T supply above. The nuclear proteasome
# capacity and the charged nuclear donor keep their starting amounts in
# l09_spop and l09_polr1a; this element only draws on them. Compare the
# peptide equivalents and the nuclear NICD4 left over with the rescue rate
# at zero, and with a smaller initial APH1A in l09_aph1a.
start: dict[Stock, Quantity] = {
    ligase: 0.5 * U,
    **{s: 0 * U for s in (stub, remnant, domain, nuclear, held, tagged, busy, products)},
}

parts = (*parts, *shared_draws(tagged))
