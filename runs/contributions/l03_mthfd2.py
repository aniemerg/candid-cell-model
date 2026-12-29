"""MAR04444. PMC5718140 demonstrates dual redox cofactor use by
purified human MTHFD2 (P13995) and dependence on folate tail length.
Select the NADP-accessible fraction in a conditional expression pulse.
Assume matching monoglutamates without extrapolating pentaglutamate
activity. Retain the MTHFD2L NAD arm and existing ring opening.
Omit parallel MTHFD2 NAD use and its own cyclohydrolase here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_mthfd2l import methenyl, methylene
from runs.contributions.l03_p5cs import nadp, nadph
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NADPFolateRedox(Component):
    source = (
        "NIST jpcrd453 section 7.81, 67UYE/RAB, spectrophotometric "
        "K' 0.14 for methylene oxidation at pH 6.9 and 298.15 K. "
        "Use as dilute coefficient ratio in a common volume, ignoring "
        "matrix pH shift. Borrow MTHFD2L unit reduction scale."
    )
    enzyme: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(0.14, nonnegative=True)
    reduce = cycle(rate=k * enzyme * ring * reduced,
                   per_cycle=[move(1, ring, bridge), move(1, reduced, oxidized)], publish_extent=True)
    oxidize = cycle(rate=ratio * k * enzyme * bridge * oxidized,
                    per_cycle=[move(1, bridge, ring), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(matrix, "nadp_accessible_mthfd2", U)
route = NADPFolateRedox(enzyme=active, ring=methenyl, bridge=methylene, reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="No assumed expression beyond optional initial sites."),
    degradation(active, 0.1 / T, source="Borrow MTHFD2L 10 T lifetime."),
)
# Vary NADPH at fixed MTHFS supply. Reduction diverts one C1
# from ring opening toward MTO1 while converting one NADPH to NADP.
start: dict[Stock, Quantity] = {active: 0 * U}
