"""Compare free PKA after a cAMP pulse with and without NPR2 input.
Track both hydrolysis products, including GUK1 conversion of GMP to GDP.
No conversion between adenine and guanine nucleotides.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_cyclase import cgmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualCyclicHydrolase(Component):
    source = (
        "Q13370 RHEA:14653, PMID 14592490. PMC2709600 reviews PDE3 "
        "substrate competition with ~10-fold greater cAMP Vmax. Borrow "
        "this family ratio for membrane PDE3B. Assume rapid access from "
        "cytosol, equal unit half-scales and 1/T maximum cAMP turnover "
        "on the PDE1A scale. Buffered water, divalent metals and protons. "
        "Use two unit hazards for cGMP access shared with PDE1A."
    )
    enzyme: Stock = reads_amount(U)
    adenyl: Stock = reads_amount(U)
    guanyl: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    ka = parameter(1 * U, within=(0.001, 1000))
    kg = parameter(1 * U, within=(0.001, 1000))
    vmax_per_site = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(guanyl, capacity=ceiling * guanyl, grant=proportional)
    _capacity = vmax_per_site * enzyme / (1 + adenyl / ka + guanyl / kg)
    clear_a = flow(source=adenyl, target=amp, rate=_capacity * adenyl / ka, publish_total=True)
    clear_g = flow(source=guanyl, target=gmp, rate=0.1 * _capacity * guanyl / kg, publish_total=True)


active = cell.stock(cytosol, "membrane_active_pde3b", U)
parts: tuple[Component, ...] = (
    DualCyclicHydrolase(enzyme=active, adenyl=camp, guanyl=cgmp, amp=amp, gmp=gmp),
    synthesis(active, 0 * U / T, source="Pulse of active membrane PDE3B, activation implicit."),
    degradation(active, 0.05 / T, source="Borrow PDE1A active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
