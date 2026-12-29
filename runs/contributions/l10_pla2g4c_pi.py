"""Calcium-independent cPLA2gamma gives ER PI a resting deacylation route.

Reactome R-HSA-1482868, ER membrane, same chemistry as R-HSA-1482825
with the catalyst set PLA2G2A or PLA2G4C (PMID 12359733, 20705608).
Select PLA2G4C. Underwood et al. 1998, J Biol Chem 273:21926, found
it lacks the calcium-binding C2 domain, carries a prenylation motif
and stays membrane bound, with highest message in heart and skeletal
muscle. PLA2G2A is secreted and is left out of this ER face step.

The distinct step is regulation. l10_cpla2_pi needs a calcium pulse
to recruit cPLA2alpha. This resident enzyme is limited by its own
abundance and by shared ER PI, so it sets LPI and arachidonate
release at resting calcium. It fills the same LPI pool, which MBOAT7
reacylates and optional ABCC1 exports toward GPR55.

Optional context. Supply 0 or 0.5 U PLA2G4C with ER PI and no
calcium pulse, then follow LPI, arachidonoyl-CoA left for LPCAT3
and free arachidonate at ALOX12. Same backbone and C20 counts as
l10_cpla2_pi. Implemented from the equations. No run has exercised it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l10_cpla2_pi import lpi
from runs.contributions.l11_alox12 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RestingPiHydrolysis(Component):
    source = (
        "R-HSA-1482868. PMID 20705608 compares vesicle kinetics across "
        "cPLA2 isoforms and reports far lower specific activity for the "
        "other isoforms than for alpha. No number is transferred. Assume "
        "0.1/(U T), a tenth of the recruited alpha scale in l10_cpla2_pi. "
        "The gamma form is less acyl selective than alpha. ER PI is "
        "unspeciated, so keep the same assumed 0.5 sn-2 arachidonoyl "
        "share and leave other sn-2 chains out, which keeps the C20 "
        "balance with MBOAT7. Its lysophospholipase activity toward the "
        "LPI product is not modeled. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    eligibility = parameter(0.5, within=(0, 1))
    cleave = cycle(rate=activity * eligibility * enzyme * substrate,
                   per_cycle=[move(1, substrate, product), form(1, acid)], publish_extent=True)


resident = cell.stock(cytosol, "er_resident_pla2g4c", U)
parts: tuple[Component, ...] = (
    RestingPiHydrolysis(enzyme=resident, substrate=er_pi, product=lpi,
                        acid=acid).named("l10_pla2g4c_pi_hydrolysis"),
    synthesis(resident, 0 * U / T, source="Optional heart or muscle cohort. Folds prenylation and ER arrival."),
    degradation(resident, 0.05 / T, source="Assume a 20 T membrane lifetime as for MBOAT7."),
)
start: dict[Stock, Quantity] = {resident: 0 * U}
