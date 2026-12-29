"""RNF41 tags neuregulin-activated ERBB3 and breaks up its signaling pair.

Reactome R-HSA-1358792 (release 99): RNF41 (NRDP1) ubiquitinates
ERBB3 in the neuregulin-bound, phosphorylated ERBB2:ERBB3 dimer.
PMID 17210635 (cultured human breast cancer cells): neuregulin
lowers ErbB3 through Nrdp1, whose stabilization after stimulation
drives the loss. No rate is reported.

l09_rnf41_erbb3 and l09_rnf41_erbb3_tag cover the unliganded
receptor. Here the free RNF41 of that file docks on the marked
NRG1:phospho-HER3:HER2 dimer of l01_erbb3. One charged UBE2D then
discharges, RNF41 leaves, and the tagged ERBB3 joins the tagged
stock of l09_rnf41_erbb3_tag for its proteasome slot. The dimer
cannot outlive its ERBB3, so NRG1 and HER2 are returned to their
free pools at that point. That return is an assumption. Loss of the
ligand with the receptor is not excluded. The HER3 phosphate goes
with the tagged chain into the peptides.

Reuse here is the dimer's own work: while it lasts it docks PI3K
again and again, and RNF41 can undock without tagging. A dimer
holding PI3K is not exposed. Each tagging ends one signaling unit
and frees one HER2 and one NRG1 to pair with a fresh ERBB3, so the
loss of signal is partly made good while ERBB3 lasts. Both ERBB3
routes draw on the same short-lived RNF41. Silent without NRG1,
ERBB3, HER2, RNF41 and charged UBE2D.

Compare PI3K-docked dimers, PIP3 and IRS1 access at equal NRG1
across RNF41 supplies. Count ERBB3, HER2, NRG1 and RNF41 in the held
stock. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_erbb3 import her2, ligand, marked
from runs.contributions.l09_rnf41_erbb3 import rnf41
from runs.contributions.l09_rnf41_erbb3_tag import tagged
from runs.contributions.l09_uba1 import charged, e2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActivatedReceptorTagging(Component):
    source = (
        "R-HSA-1358792, PMID 17210635. Assumed, the values of the "
        "unliganded route: 1/(U T) docking, 0.5/T escape and 1/(U T) "
        "transfer at unit charged UBE2D. No preference of RNF41 for "
        "either receptor state is reported."
    )
    ligase: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * dimer,
                 per_cycle=[spend(1, ligase), spend(1, dimer), form(1, held)])
    undock = cycle(rate=escape * held,
                   per_cycle=[spend(1, held), form(1, ligase), form(1, dimer)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[spend(1, held), move(1, donor, spent), form(1, ligase),
                           form(1, tagged), form(1, ligand), form(1, partner)],
                publish_extent=True)


held = cell.stock(cytosol, "rnf41_nrg1_pher3_her2", U)
parts: tuple[Component, ...] = (
    ActivatedReceptorTagging(ligase=rnf41, dimer=marked, held=held, donor=charged, spent=e2,
                             tagged=tagged, ligand=ligand,
                             partner=her2).named("l09_rnf41_active_erbb3_tagging"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
