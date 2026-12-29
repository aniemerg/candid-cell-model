"""Compare optional PFKM sites at fixed ATP and F6P with and without
free UTP. Each ALDOA substrate costs one donor phosphate, producing
one ADP or UDP. Do not draw on the separately reserved glycan UTP.
Leave existing PFKL outside this muscle cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pfkfb4 import f26bp
from runs.contributions.l02_glycan import udp
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_fbp2 import f6p, fbp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MusclePhosphofructokinase(Component):
    source = (
        "Human-GEM MAR04301, human P08237 isoform PMC7702303. "
        "UTP use borrowed from rabbit muscle PFK PMID 2982370. "
        "Assume 0.1 relative donor weight, dilute F6P, buffered Mg "
        "and protons. Borrow l08_glycolysis ATP occupancy and inhibition "
        "scales 0.5 and 2 U, ignoring changes in AMP and citrate."
    )
    # MAR04297 product. Human PFK-M AC50 6.27 micromolar, PMC7702303
    # Table S5, at l09_pfkfb2 scale 100 micromolar/U. Assume rapid
    # nondepleting occupancy and modest 50% maximal increase for both
    # donors. Compare ALDOA supply at matched F6P across PFKFB inputs.
    regulator: Stock = reads_amount(U)
    gain = parameter(0.5, nonnegative=True)
    half = parameter(0.0627 * U, within=(0.001, 1000))
    _activation = 1 + gain * regulator / (regulator + half)
    sites: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    relative = parameter(0.1, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    _scale = activity * sites * _activation * sugar / (0.5 * U + atp + relative * utp) / (1 + atp / (2 * U))
    adenine = cycle(
        rate=_scale * atp, per_cycle=[move(1, sugar, bis), move(1, atp, adp)], publish_extent=True,
    )
    uracil = cycle(
        rate=_scale * relative * utp, per_cycle=[move(1, sugar, bis), move(1, utp, udp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_pfkm_sites", U)
route = MusclePhosphofructokinase(sites=active, sugar=f6p, bis=fbp, regulator=f26bp,
                                   atp=atp_c, adp=adp_c, utp=utp, udp=udp)
parts: tuple[Component, ...] = (
    route, degradation(active, 0.1 / T, source="Finite tetramer site pulse. Borrow PFKL mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
