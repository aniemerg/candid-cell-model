"""Q9Y264 ANGPT4. A third outside ligand competing for unoccupied
endothelial Tie2.

PMID 10051567 (Valenzuela et al., PNAS 1999, receptor phosphorylation
in cells): human angiopoietin-4 activates Tie2. PMID 15284220 (Lee et
al., FASEB J 2004, human endothelial cells): Ang4 induces Tie2 and
downstream AKT phosphorylation as an agonist. The protein is secreted
and has no source in this cell, so it arrives as an outside pulse,
off by default.

Recruited partner: the unoccupied Tie2 receptor set that l04_angpt2
shares between Ang1 and Ang2. Second steps: committed sets join the
common stimulated Tie2 of l06_tek and continue to tail marking, p85
docking and PIP3, while receptor held by Ang4 is unavailable to the
other two ligands. Compare early p85 docking and Ang1 occupancy at
fixed Ang1 as Ang4 supply varies. Per ligand count free, bound and
cumulative commitment. Ligand stays with the committed set.

Borrowed or assumed: Ang1 association 2/(U T), release 0.5/T and the
full 1/T commitment rate, since the cited work shows agonism without
a relative efficacy. One oligomer equivalent per receptor set, with
valency and clustering folded into commitment. Tie1 and VE-PTP
effects on Ang4 are not assigned. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_angpt2 import Tie2Occupancy, receptor
from runs.contributions.l06_tek import stimulated
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Angpt4Occupancy(Tie2Occupancy):
    source = (
        "PMID 10051567 and PMID 15284220, agonism at human Tie2. "
        "Borrow the Ang1 binding, release and commitment scales of "
        "l04_angpt2 with no difference assigned."
    )


ang4 = cell.stock(cytosol, "outside_angpt4_sets", U)
third = cell.stock(cytosol, "angpt4_tek", U)
parts: tuple[Component, ...] = (
    Access(pool=third).named("l05_angpt4_tek_access"),
    Angpt4Occupancy(ligand=ang4, receptor=receptor, bound=third,
                    active=stimulated).named("l05_angpt4_capture"),
)
start: dict[Stock, Quantity] = {ang4: 0 * U, third: 0 * U}
