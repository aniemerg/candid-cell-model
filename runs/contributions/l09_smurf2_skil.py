"""Nuclear SMURF2 docks on SMAD2-held SnoN and tags it alongside RNF111.

Reactome R-HSA-2186747 (release 99, Reaction, nucleoplasm, inferred):
activated SMAD2/3:SMAD4 holding SKI or SKIL with NCOR and RNF111 or
SMURF2, plus Ub, gives Ub-SKI/SKIL and releases the ligase, NCOR and
the SMAD complex. PMID 11389444 (human proteins in cultured cells):
TGF-beta induces a SMAD2-SMURF2 complex that ubiquitinates SnoN
(SKIL) and sends it to the proteasome. PMID 17591695 and 17510063
give the RNF111 (Arkadia) route. No rate constant is reported.

The RNF111 alternative is already present for SKI in l09_rnf111 and
for SKIL in l12_skil. Add the other ligase of the event where it is
supported: SMURF2 on SnoN held by the SMAD2-containing reporter pair
of l12_skil. Reuse the nuclear SMURF2 pool of l04_fubp1, which AIMP2,
RUNX3 and cytosolic export also draw on, and nuclear donor packages.
SMURF2 is an optional pulse that starts empty, so the route is silent
by default. NCOR has no pool and stays implicit as in l12_skil.

Reuse competes with commitment: SnoN can leave the pair untagged in
l12_skil, and docked SMURF2 can escape. At transfer SMURF2 and the
promoter-bound SMAD pair are released and tagged SnoN joins the stock
that l12_skil delivers to nuclear proteasomes.

Compare, at fixed SnoN and RNF111, l07_rbpms.message and free nuclear
SMURF2 for its other clients with and without a SMURF2 pulse.
Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_fubp1 import smurf
from runs.contributions.l07_rbpms import occupied
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l12_skil import repressed, tagged
from runs.nuclear_inventory import cell, nucleus


class SmadSmurfSnoN(Component):
    source = (
        "R-HSA-2186747 with its binding step R-HSA-2186741, PMID "
        "11389444. Assumed, replaceable values on the scale of the "
        "other SMURF contacts: 1 T docking of one SMURF2 on the "
        "SMAD2 of the repressed pair at unit ligase, 2 T escape, "
        "and HECT transfer at 1/(U T) of one nuclear donor package "
        "per SnoN with chain length pooled. SMURF2 is held from "
        "docking and released at transfer."
    )
    ligase: Stock = reads_amount(U)
    repressed: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * repressed,
                 per_cycle=[move(1, repressed, docked), spend(1, ligase)])
    undock = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, repressed), form(1, ligase)])
    tag = cycle(rate=transfer * docked * donor,
                per_cycle=[spend(1, docked), spend(1, donor), form(1, ligase),
                           form(1, released), form(1, tagged)], publish_extent=True)


docked = cell.stock(nucleus, "smurf2_smad_reporter_skil", U)
parts: tuple[Component, ...] = (
    SmadSmurfSnoN(ligase=smurf, repressed=repressed, docked=docked, donor=nuclear_donor,
                  released=occupied, tagged=tagged).named("l09b_smurf2_skil"),
)
# Docked counts one SnoN, one SMURF2, the promoter, SMAD4 and the two
# SMAD2 marks. Nuclear SMURF2, the repressed pair and donor packages
# keep the policies already published for them.
start: dict[Stock, Quantity] = {docked: 0 * U}
