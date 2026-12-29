"""UPM-P47985 UQCRFS1 processing inside complex III.

UniProt P47985 PTM and PMID 28673544 (mammalian cells and tissues,
species not rechecked): the Rieske protein enters complex III with its
presequence. The core subunits UQCRC1 P31930 and UQCRC2 P22695,
homologs of the two MPP subunits, cut it inside the assembled
complex. The N-terminal fragments stay lodged in the complex and
lower its activity until they are cleared. TTC19 binds complex
III after Rieske incorporation and is needed for that clearance.
Without TTC19 fragments build up and complex III activity falls.

Until now l03_uqcc6 passed a completed unit straight into active
complex III. Here the unit first holds an unprocessed Rieske
protein, then a cut one with its fragment, and joins the active
pool only once the fragment is cleared. The quinol oxidation of
l10_respiration and the supercomplex of l03_cox7a2l read the
active pool, so both wait for processing and for TTC19.

Limiting cases, replaceable. A unit with an unprocessed or
fragment-laden Rieske protein has no activity. The source shows
impaired, not absent, activity. Cleavage is intrinsic to each
unit, since the core subunits are part of it. The cleaved
fragment is not tracked after clearance. The two intermediates
are not retired, so a unit is conserved across the three states.
Only new units from the assembly pulse of l03_uqcc6 pass through
here. The resting pool of l10_respiration is taken as processed.
That pulse now reaches the active pool about two T later.

Mathieson PMID 29449567 Data 2 rows 5253, 5251 and 5252 set the
complex III loss in l10_respiration. Niu PMID 35579278 EV2 Tab3:
UQCRFS1 3.92e6 (row 4391), UQCRC1 4.69e6 (row 4075), UQCRC2
9.14e6 (row 3813) copies per hepatocyte, not mapped to U. No
TTC19 count or half-life in the packet. Unknown, not zero.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_respiration import active_iii
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RieskeProcessing(Component):
    source = (
        "Assumed. Cleavage by the unit's own core subunits with a "
        "mean 1 T. Clearance with a mean 1 T at unit TTC19, which is "
        "read and retained, and a mean 20 T without it. PMID 28673544 "
        "gives the order of events and the TTC19 dependence, no rates."
    )
    unprocessed: Stock = reads_amount(U)
    laden: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    cleavage = parameter(1 / T, nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    unaided = parameter(0.05 / T, nonnegative=True)
    cleave = cycle(rate=cleavage * unprocessed,
                   per_cycle=[move(1, unprocessed, laden)], publish_extent=True)
    clear = cycle(rate=(unaided + assisted * helper) * laden,
                  per_cycle=[move(1, laden, cleared)], publish_extent=True)


unprocessed = cell.stock(matrix, "ciii_unprocessed_uqcrfs1", U)
laden = cell.stock(matrix, "ciii_uqcrfs1_fragment_laden", U)
ttc19 = cell.stock(matrix, "inner_membrane_ttc19", U)
parts: tuple[Component, ...] = (
    RieskeProcessing(unprocessed=unprocessed, laden=laden, cleared=active_iii,
                     helper=ttc19).named("l03b_rieske_processing"),
    synthesis(ttc19, 0.05 * U / T, source="Assume balance at unit TTC19. Absorbs translation and import."),
    degradation(ttc19, 0.05 / T, source="Assumed 20 T mean life. No measured value in the packet."),
)
# Illustrative: run the l03_uqcc6 assembly pulse at one and zero U of
# TTC19 and compare active complex III, quinol use and fragment-laden
# units.
start: dict[Stock, Quantity] = {unprocessed: 0 * U, laden: 0 * U, ttc19: 1 * U}
