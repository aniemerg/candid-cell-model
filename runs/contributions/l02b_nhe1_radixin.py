"""NHE1 holds open radixin at the cortex without moving a proton, so the
tether that NHERF1 and ABCC2 need is partly spoken for.

The step behind the signed edge. The edge establishes nothing, so the
record was read. Measured, Denker 2000 Mol Cell 6:1425 (PMID 11163215,
the primary record behind this edge; the other two, PMID 11279064 and
PMID 10592173, are the same group's related work and add no separate
mechanism used here): the Na-H exchanger NHE1 binds ERM proteins
directly through its cytoplasmic juxtamembrane region, and that binding
anchors the cortical cytoskeleton and sets cell shape independently of
H+ translocation. So the physiological step is a direct NHE1-to-ERM
contact at the membrane, and the sign is right: NHE1 is what puts
radixin there.

What is new. runs.contributions.l12_radixin builds the open radixin
tether through PIP2 docking and ROCK2 Thr564 phosphorylation and then
anchors NHERF1 on its exposed FERM domain, and
runs.contributions.l12_rdx_abcc2 hangs the canalicular transporter off
the same tether. runs.contributions.l08_nhe1 carries surface NHE1 with
CHP1 and its RSK and ROCK2 marks, and runs.contributions.l12b_nhe1_chp1
carries the CHP1 occupancy. Nothing joined the exchanger to an ERM
protein, so NHE1's cytoskeletal job, the one the record shows is
separable from ion transport, was absent.

What changes over time: open radixin tethers move reversibly into an
NHE1-held cortical state, at a rate that rises with surface NHE1 and
saturates.

What another component sees, by stock:

* runs.contributions.l12_radixin owns the open tether and its
  allocation. Radixin held by NHE1 is radixin that cannot take NHERF1
  there, so the early free scaffold that module compares against
  NaPi-IIa changes, and it is radixin that cannot carry the canalicular
  ABCC2 in l12_rdx_abcc2, so the bile thyroxine-glucuronide output
  there falls. Both effects run only while NHE1 holds it; the tether is
  returned whole on release.
* No actin is accounted again here. l12_radixin states that each tether
  already contains one PIP2 and one filament unit and that both tether
  states count in the polymer balance; the NHE1-held state carries the
  same contents, so cortical actin follows the tether rather than being
  spent a second time. That is how the record's cortical anchoring
  shows up in this cell: an NHE1-held tether is a filament held at the
  membrane by the exchanger instead of by NHERF1.
* runs.contributions.l08_nhe1 owns the surface exchanger. It is read,
  never spent, which is the whole point of the record: binding ERM does
  not stop the exchanger, so every NHE1 in this contact keeps whatever
  Na-H exchange that module gives it, and the CHP1 and phospho states
  of l12b_nhe1_chp1 and l08_rsk_nhe1 are untouched.

What the read absorbs. Treating NHE1 as an abundance that sets the rate
rather than as a spent site leaves the occupancy of NHE1 tails
unresolved: how many ERM proteins one exchanger holds, and what
fraction of exchangers are engaged at once. The record shows the
contact and its independence from transport, not a stoichiometry. The
alternative, spending an NHE1 site, would have wrongly removed the
exchanger from its own transport pool, so this is the lesser
approximation. Both the basal and the pSer648 surface states are read,
because the juxtamembrane contact the record maps has no reported
dependence on that mark.

Ezrin and moesin are left alone. The record is about ERM proteins
generally and this cell carries ezrin in l01_ezrin and l12_ezr as well,
but the assignment names radixin, l12_radixin is where the open tether
and its allocation already live, and adding the same contact to ezrin
would mean a second declaration of the same mechanism rather than a
connection. It is named rather than done.

Conditional on the relevant state: nothing runs without surface NHE1
and an open radixin tether, and the tether itself needs the PIP2 and
ROCK2 inputs l12_radixin conditions it on. All are zero by default.

Borrowed context, not used to set a rate: SLC9A1 at 6.14e+03 total
copies per primary human hepatocyte (Niu 2022, PMID 35579278, EV2 Tab3
row 3711), and radixin half-lives of 50.431 and 51.824 h
in non-dividing primary human hepatocytes (Mathieson 2018, PMID
29449567, Data 2 row 3944). Neither is mapped to U or to T. l08_nhe1 owns the exchanger's supply and loss and l12_radixin
the radixin pool's, so no second loss is added here.

Suggested comparison, once runs are enabled again: with the radixin
route supplied as l12_radixin describes, vary surface NHE1 from 0 to
1 U and read the NHE1-held tether, the free tether, NHERF1-anchored
radixin and canalicular ABCC2 with its bile output. Nothing here
predicts cell shape, which is what the record measured.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_nhe1 import active as nhe1_sites, marked as nhe1_marked
from runs.contributions.l12_radixin import tether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ErmCorticalAnchoring(Component):
    """One open radixin per NHE1 contact, returned on release."""

    source = (
        "Measured, PMID 11163215 (Denker 2000 Mol Cell 6:1425): NHE1 "
        "binds ERM proteins directly through its cytoplasmic "
        "juxtamembrane region, and this anchors the cortical "
        "cytoskeleton and determines cell shape independently of H+ "
        "translocation. Direction and independence only; the work "
        "reports no affinity, no residence time and no occupancy, so "
        "none is taken. Assumed: one radixin per contact. Borrowed: "
        "1/(U T) capture and 0.5/T release, the scales l12_radixin "
        "already uses for NHERF1 on the same tether, so the exchanger "
        "and the scaffold bid for it on equal assumed terms and any "
        "difference comes from supply. Assumed: a 1 U half-saturating "
        "exchanger term, the house half-scale; it is zero without NHE1 "
        "and never divides by a pool that can be empty. The exchanger "
        "is read and retained, never spent, which is what the "
        "independence from H+ translocation requires: an NHE1 holding "
        "radixin still exchanges. The tether's PIP2 and filament go "
        "with it and are not counted again, following l12_radixin's "
        "own statement that both tether states count in the polymer "
        "balance."
    )
    exchanger: Stock = reads_amount(U)
    exchanger_marked: Stock = reads_amount(U)
    open_tether: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchanger_half = parameter(1 * U, within=(0.001, 1000))
    _surface = exchanger + exchanger_marked
    bind = cycle(
        rate=capture * open_tether * _surface / (exchanger_half + _surface),
        per_cycle=[move(1, open_tether, held)],
        publish_extent=True,
    )
    leave = cycle(rate=release * held, per_cycle=[move(1, held, open_tether)])


# Owned here: the NHE1-held tether only. The open radixin tether and its
# allocation stay with l12_radixin, the surface exchanger and its states
# with l08_nhe1 and l12b_nhe1_chp1, PIP2 with l05_bdkrb2 and the
# filament with destinations. No synthesis or degradation is declared:
# both partners have owners for their supply and loss, and l12_radixin
# treats occupied tethers as held rather than retired, which this state
# follows. The held pool is spent by one cycle only, its own release, so
# it needs no allocation policy. Zero is a stated starting condition.
held = cell.stock(cytosol, "nhe1_rdx_cortical_tether", U)
parts: tuple[Component, ...] = (
    ErmCorticalAnchoring(exchanger=nhe1_sites, exchanger_marked=nhe1_marked,
                         open_tether=tether, held=held).named("l02b_nhe1_radixin_anchoring"),
)
# One radixin is counted across the mobile, PIP2-docked, phosphorylated,
# open, NHERF1-anchored and NHE1-held states, and one filament unit in
# each of the last three.
start: dict[Stock, Quantity] = {held: 0 * U}
