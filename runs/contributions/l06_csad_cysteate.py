"""Human-GEM 2.2.0 MAR08065 (CC BY 4.0), RHEA:25222.
Compare sulfopyruvate and taurine available for BAAT over CSAD
inputs. One C3 cysteate gives C2 taurine and CO2, retaining both
sulfur and nitrogen. No FMO1 or NADPH needed for this branch.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_csad import csad, gas, product
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cysteate import cysteate


class CysteateDecarboxylation(Component):
    source = (
        "Q9Y600 and doi:10.3390/life11050438 Fig 3 support human "
        "CSAD conversion of cysteate. Assume one quarter of the "
        "preferred sulfinoalanine dilute coefficient for comparison. "
        "No measured selectivity inferred. PLP retained, H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * substrate,
                    per_cycle=[move(1, substrate, amine), form(1, carbon)], publish_extent=True)


parts: tuple[Component, ...] = (
    CysteateDecarboxylation(enzyme=csad, substrate=cysteate, amine=product, carbon=gas),
    Access(pool=cysteate).named("cytosolic_cysteate_access"),
)
start: dict[Stock, Quantity] = {}
