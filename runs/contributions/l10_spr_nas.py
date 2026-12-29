"""N-acetylserotonin occupies sepiapterin reductase and gates the last BH4 steps.

Reactome R-HSA-1475414, cytosol, PMID 1883349 for the human enzyme.
l05_spr already reduces 6-pyruvoyltetrahydropterin to BH4 in two
NADPH steps on the active dimer, fed by l10_pts. The distinct step
added here is a regulator of that dimer. PMID 23640889 shows that
N-acetylserotonin blocks sepiapterin reduction by cloned human SPR.
Auerbach et al. 1997, EMBO J 16:7219, placed N-acetylserotonin in
the pterin pocket of the mouse enzyme and proposed feedback from
the indoleamine branch, whose first step needs BH4.

Limits. NADPH, the PTS product and now the free share of the dimer.
Next uses. Less free dimer slows both reductions, so less BH4
reaches PAH, TH, TPH, NOS and AGMO and the PTS product waits. Held
N-acetylserotonin is withheld from ASMT, so melatonin sees it too.

Conditional pineal or enterochromaffin context with AANAT supplied.
Compare BH4 and tyrosine output at 0 and 0.5 U N-acetylserotonin
with matched NADPH and precursor. Free plus held dimer is the SPR
total. Free, held and methylated forms carry the acetylserotonin.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_asmt import intermediate as nas
from runs.contributions.l05_spr import dimer
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IndoleamineOccupancy(NucleosomeContact):
    source = (
        "PMID 23640889 and Auerbach et al. 1997, EMBO J 16:7219. Binding "
        "in the substrate pocket is competitive with pterin. Occupancy "
        "by the pterin substrates is negligible in l05_spr, so model it "
        "as reversible removal of free dimer. Inhibition is tight in "
        "vitro. No constant is transferred. Assume a 0.1 U half scale, "
        "10/(U T) capture against 1/T release. One N-acetylserotonin per "
        "dimer unit, although each dimer has two pockets. The held dimer "
        "is protected from loss. NADPH binding is left unchanged."
    )


held = cell.stock(cytosol, "spr_dimer_n_acetylserotonin", U)
parts: tuple[Component, ...] = (
    IndoleamineOccupancy(reader=nas, free=dimer, bound=held, association=10 / (U * T),
                         release=1 / T).named("l10_spr_nas_occupancy"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
