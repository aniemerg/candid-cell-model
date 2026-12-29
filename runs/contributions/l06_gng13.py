"""Q9P2W3 (GNG13). At matched folded GNB5 vary G gamma 13 and compare
the folded GNB5 left on CCT for RGS6, RGS7, RGS9 and RGS11, the RGS
dimers they form with their G alpha o reset, and CCT returned to
other clients. G gamma 13 takes one folded GNB5 from CCT as an
alternative to the GGL domain of an R7 RGS protein, and CCT leaves.
Each held unit is one G gamma 13, one GNB5 and one CCT. Each dimer is
one G gamma 13 and one GNB5.

Physical interaction only: G beta 5 with G gamma 13 in cells. No
effector output of that dimer is measured, so it gets none here.
The partner released to the second step is therefore GNB5 itself:
what G gamma 13 takes, the RGS partners cannot. Pairings of G gamma
13 with other G beta subunits reported elsewhere, its prenyl
processing and its taste-cell context are left out, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gnb5 import cct, folded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaThirteenPairing(Component):
    source = (
        "PMID 12606627 (Zhou 2003, FRET between tagged pairs in human "
        "embryonic kidney 293 cells) G beta 5 interacts with G gamma 2 "
        "and G gamma 13, and with RGS11 through its GGL-containing "
        "N terminus. No affinity, rate or stoichiometry is reported. "
        "Assumed: 1:1, the RGS handoff order of l05_rgs6 with capture "
        "on CCT at the borrowed 1/(U T) and 1 T CCT release, no "
        "preference between G gamma 13 and an RGS partner at unit "
        "amounts, and no return of GNB5 from the dimer. A measured "
        "preference of GNB5 for GGL domains would lower this capture."
    )
    folded: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=capture * folded * gamma,
                    per_cycle=[move(1, folded, held), spend(1, gamma)])
    deliver = cycle(rate=release * held,
                    per_cycle=[move(1, held, dimer), form(1, cage)], publish_extent=True)


# Owned here: free G gamma 13, its CCT-held pair and the released dimer.
# Folded GNB5 and CCT keep their owners (l02_gnb5, l02_folding) and the
# one policy on folded GNB5 stays folded_gnb5_access in l05_rgs6.
gamma, held, dimer = states = tuple(
    cell.stock(cytosol, label, U) for label in ("free_gng13", "gng13_gnb5_cct", "gnb5_gng13")
)
parts: tuple[Component, ...] = (
    GammaThirteenPairing(folded=folded, gamma=gamma, held=held, dimer=dimer,
                         cage=cct).named("l06_gng13_gnb5_pairing"),
    Access(pool=gamma).named("l06_gng13_free_access"),
    synthesis(gamma, 0 * U / T, source="Optional G gamma 13 supply. No Translation makes it yet."),
    degradation(gamma, 0.1 / T, source="Assume 10 T lifetime for unpaired G gamma 13."),
    degradation(dimer, 0.1 / T, source=(
        "Assume 10 T dimer lifetime, half that of the RGS6 dimer, as a "
        "placeholder for a less stable G beta 5 gamma pair."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
