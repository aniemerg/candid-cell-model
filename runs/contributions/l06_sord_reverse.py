"""MAR04315 reverse only. Compare KHK and GLUT5 flux at matched
fructose and varying NADH. Forward SORD turnover on either polyol
remains in l01_dcxr. Track one C6 sugar and one nicotinamide
cofactor per event. Buffer H+. Short pulse approximation, no
equilibrium constant inferred from the separate rate laws.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dcxr import sord, route, fructose, sorbitol, nad, nadh


class FructoseReduction(Component):
    source = (
        "Human SORD UniProt Q00796 D-fructose Km 0.14 M and kcat "
        "45/s at pH 7.1. Convert Km using l01_dcxr 1 mM/U. Keep "
        "its 1/T ceiling without mapping seconds to T. Assign only "
        "sites outside its NAD+ fraction to reverse flux. Assume "
        "NADH half scale equals the NAD+ scale pending binding data."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    polyol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    midpoint = parameter(140 * U, within=(0.001, 1000))
    _free = enzyme * route.kn / (route.kn + spent)
    reduce = cycle(rate=route.oxidation * _free * donor / (route.kn + donor)
                   * sugar / (midpoint + sugar),
                   per_cycle=[move(1, sugar, polyol), move(1, donor, spent)], publish_extent=True)


parts: tuple[Component, ...] = (
    FructoseReduction(enzyme=sord, sugar=fructose, polyol=sorbitol, donor=nadh, spent=nad),
)
start: dict[Stock, Quantity] = {}
