"""R-HSA-1675813. A PI 4-kinase makes PI4P locally at the ER, so the
counter-ligand the ORP exchangers spend no longer has to be imported
from the plasma membrane.

Reactome phosphorylates PI to PI4P at the ER membrane with PI4KA or
PI4K2B. Wong, Meyers and Cantley 1997 (J Biol Chem 272:13236-41, PMID
9148941) mapped the subcellular locations of the PI 4-kinase isoforms,
which is the basis for placing one at this membrane; Nakagawa et al.
1999 (Biochim Biophys Acta 1437:341-56, PMID 10101268) expressed and
characterised the type III alpha enzyme; and Wei et al. 2002 (J Biol
Chem 277:46586-93, PMID 12324459) showed the type II beta enzyme is a
cytosolic and peripheral membrane protein recruited to the plasma
membrane and activated by Rac-GTP.

What was wrong before. l05_orp6 declares er_pi4p and l11_osbp spends it,
but the only way it appeared was ORP6 counter-transport bringing it in
from the plasma membrane in exchange for phosphatidylserine. The ER
could not make its own, so the gradient that drives those exchanges ran
backwards: PI4P had to be taken from the compartment it is normally
spent against. Meanwhile the ER PI of l01_pitpna was drawn only by
carriers, PITPNA, PITPNB and SCP2, which move it elsewhere rather than
convert it. This adds the local kinase, so ER PI becomes ER PI4P on the
spot.

Which enzyme and form, and what distinguishes the product. An ER-facing
PI4K2B cohort, supplied and retired here as an effective pool, because
the cell's other cohort of that kinase is the Golgi one l11_golgi_pi4k2b
owns and this membrane needs its own. The product is the counter-ligand
of the ORP family: ORP6 in l05_orp6 spends ER PI4P to drive
phosphatidylserine from ER to plasma membrane, and OSBP in l11_osbp
spends it against sterol at ER-Golgi contacts, both through the one
share l05_orp6 owns. So local synthesis is what pays for those two
transfers, and a run with this step off shows them running only as far
as imported PI4P allows. The phosphate comes from ATP, which the whole
cell spends.

Counts. One PI becomes one PI4P and one ATP becomes ADP, with the
phosphate carried on the lipid, so no free phosphate is released.
Magnesium and water are buffered.

What the effective pool and rate absorb. Recruitment of a peripheral
kinase to the membrane, which PMID 12324459 measured for the plasma
membrane and which no step here resolves, and the choice between the
type II beta and type III alpha enzymes, which PMID 9148941 separates by
location but not by rate at this membrane. The Rac-GTP term carries the
measured activation as a stimulation above a basal rate; that
measurement was made at the plasma membrane, so applying it to an ER
cohort is an extrapolation, and with the l11_armus Rac-GTP pool empty by
default the step runs at its basal rate and the extrapolation changes
nothing until that pool is supplied.

Optional context. With ER PI supplied, follow ER PI4P, ORP6
phosphatidylserine transfer, OSBP sterol exchange and the ER PI left for
PITPNA and SCP2, with this kinase at 0 and 1 U, then add Rac-GTP.
Implemented from the equations and parse-checked only. No run has
exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l05_orp6 import er_pi4p
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErPiPhosphorylation(Component):
    source = (
        "R-HSA-1675813, PI4K2B Q8TCG2 from the listed catalysts. "
        "Measured, PMID 9148941: the PI 4-kinase isoforms occupy "
        "different subcellular locations, which is why an ER-facing "
        "cohort is separate from the Golgi one. Measured, PMID 12324459: "
        "the type II beta enzyme is cytosolic and peripheral, recruited "
        "to membrane and activated by Rac-GTP, measured at the plasma "
        "membrane. Measured, PMID 10101268: the type III alpha enzyme was "
        "expressed and characterised, the untaken alternative here. None "
        "of the three gives a turnover number for this membrane. "
        "Borrowed: the 1/(U U T) dilute coefficient and the one ATP per "
        "lipid phosphorylation used by the PI4KA step of l11_scp2 at the "
        "plasma membrane, so the two membranes differ only by their pools "
        "and their enzyme cohorts. Assumed: a fivefold ceiling on Rac-GTP "
        "stimulation with the 1 U midpoint used for unit partners here, "
        "carrying the measured direction and not its magnitude, and the "
        "extrapolation from the plasma membrane noted above; the midpoint "
        "is positive, so the divisor is never zero and the factor is 1 at "
        "zero Rac-GTP. Not modeled: SAC1 return of ER PI4P to PI, which "
        "would close a futile cycle this cell has no rate for, and the "
        "5-kinases that would take PI4P further."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    stimulation = parameter(4, nonnegative=True)
    phosphorylate = cycle(
        rate=activity * enzyme * lipid * atp
        * (1 + stimulation * activator / (midpoint + activator)),
        per_cycle=[move(1, lipid, product), move(1, atp, adp)],
        publish_extent=True,
    )


# One new stock, declared and started here only: the ER-facing kinase
# cohort. The ER PI belongs to l01_pitpna, the ER PI4P to l05_orp6 with
# the share it owns, the Rac-GTP to l11_armus and the nucleotides to
# l10_exchange. The ER PI is moved, not pooled, so the lipid count is
# conserved across the two states.
active = cell.stock(cytosol, "er_active_pi4k2b", U)
parts: tuple[Component, ...] = (
    ErPiPhosphorylation(enzyme=active, lipid=er_pi, product=er_pi4p, activator=rac,
                        atp=atp_c, adp=adp_c).named("l10b_er_pi4k2b_phosphorylation"),
    synthesis(active, 0.05 * U / T,
              source="Balanced supply at 1 U. Absorbs recruitment of the peripheral kinase to this membrane."),
    degradation(active, 0.05 / T, source="Borrow the 20 T membrane lifetime used for the ER transferases here."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
