"""UPB-O60296-Q8IXI2. Miro1 holds TRAK2 and loads kinesin-1 on mitochondria.

PMID 16630562 (Fransson et al. 2006, Biochem Biophys Res Commun
344:500; COS cells). Miro-1 and Miro-2 bind the kinesin-binding
proteins GRIF-1 (TRAK2) and OIP106 (TRAK1), and active Miro-1 clusters
mitochondria, so Miro links the organelle to microtubule transport.
PMID 19135897 (Wang and Schwarz 2009, Cell 136:163) and PMID 19249275
(MacAskill et al. 2009, Neuron 61:541), both in rat neurons: calcium
on the Miro EF hands arrests kinesin-1 driven movement.

Untagged outer membrane RHOT1 of l01_rhot1 reversibly holds mobile
TRAK2 of l09_trak2. The held adaptor boards mobile kinesin-1 of
l01_syne4. A loaded unit makes one run on microtubule polymer for one
ATP budget unit, then the motor leaves and TRAK2 stays on Miro1.
Exchangeable calcium slows runs without detaching the motor, as in
PMID 19135897.

Another component sees less mobile TRAK2 for Kir2.1 delivery, less
mobile kinesin-1 for the SYNE4, Gadkin and Kir2.1 routes, and less
untagged RHOT1 for Parkin and for the TRAK1 route of l01b_kif5c_trak1,
which loads the same RHOT1 in one step and has no calcium arrest. Compare Kir2.1 surface arrival and RHOT1
tagging as RHOT1 or TRAK2 varies, and run extent across calcium at
fixed partners. With calcium high, kinesin-1 stays held on arrested
units. Position of mitochondria is not tracked. Only the run count
and the ATP spent leave this module. Dynein on TRAK2, the first
GTPase domain state and release by tagging of a held RHOT1 are
unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_rhot1 import states
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_trak2 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MiroAdaptor(SkaPairing):
    source = (
        "PMID 16630562, qualitative binding. No affinity was taken "
        "from it. One TRAK2 per RHOT1, with the l01_ska2 values of "
        "1/(U T) encounter and 2 T residence, assumed on the "
        "illustrative U, T scale. Only untagged RHOT1 binds."
    )


class MitochondrialRun(Component):
    source = (
        "PMID 19135897 and PMID 19249275, qualitative. No rate was "
        "taken from them. Borrow l12_ap1ar and l09_trak2: one "
        "kinesin-1 per held adaptor at 1/(U T), one ATP budget unit "
        "per run at 1/(U T) and half track access at 1 U polymer. "
        "Calcium half-arrest at 1 U is assumed. Micromolar calcium "
        "binds Miro1 (PMID 19249275), but U is not mapped to a "
        "concentration. A stalled motor falls off at an assumed "
        "0.25/T. Run length and step number per run are absorbed in "
        "the budget unit."
    )
    held: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    brake: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    reach = parameter(1 * U, within=(0.001, 1000))
    arrest = parameter(1 * U, within=(0.001, 1000))
    fall = parameter(0.25 / T, nonnegative=True)
    board = cycle(rate=association * held * motor,
                  per_cycle=[move(1, held, loaded), spend(1, motor)])
    run = cycle(rate=travel * loaded * atp * track / (reach + track) * arrest / (arrest + brake),
                per_cycle=[move(1, loaded, held), form(1, motor), move(1, atp, adp), form(1, pi)],
                publish_extent=True)
    drop = cycle(rate=fall * loaded, per_cycle=[move(1, loaded, held), form(1, motor)])


held = cell.stock(cytosol, "outer_membrane_rhot1_trak2", U)
loaded = cell.stock(cytosol, "rhot1_trak2_kinesin1", U)
parts: tuple[Component, ...] = (
    MiroAdaptor(first=states[0], second=free, pair=held).named("l12_trak2_rhot1_binding"),
    MitochondrialRun(held=held, motor=mobile, loaded=loaded, track=polymer, brake=calcium,
                     atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12_trak2_rhot1_kinesin_run"),
    Access(pool=held).named("l12_rhot1_trak2_access"),
    Access(pool=loaded).named("l12_rhot1_trak2_kinesin_access"),
)
# Held and loaded each count one RHOT1 and one TRAK2. Loaded also counts
# one kinesin-1. RHOT1 in these two forms is outside the ubiquitin ladder
# of l01_rhot1 until TRAK2 leaves.
start: dict[Stock, Quantity] = {held: 0 * U, loaded: 0 * U}
