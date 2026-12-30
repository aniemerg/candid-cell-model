"""O76083, RHEA:16957. Wild-type human PDE9A catalytic-domain
comparison (PMID 21483814): cGMP Km 0.113 µM, kcat 0.18/s versus
cAMP Km 501 µM, kcat 2.37/s. Apply the PDE4C bulk mapping of 1 µM/U
to both cyclic nucleotides. Preserve only the turnover ratio because
T is uncalibrated. Higher saturated cAMP turnover coexists with much
lower dilute cAMP efficiency.

Pulse a cytosol-accessible enzyme cohort with NPR2 input. GMP feeds
the GUK1 route in l03_pde1a. Removing cGMP also relieves competition
at PDE3B. Count each base separately. No cardiac microdomain inferred.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_cyclase import cgmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PdeNine(Component):
    source = (
        "Assume mutually exclusive catalytic occupancy and buffered "
        "metal, water and protons. Anchor saturated cGMP turnover to "
        "the illustrative 1/T PDE1A scale. Existing cyclic pools own allocation."
    )
    enzyme: Stock = reads_amount(U)
    guanyl: Stock = reads_amount(U)
    adenyl: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    kg = parameter(0.113 * U, within=(0.001, 1000))
    ka = parameter(501 * U, within=(0.001, 10000))
    turnover = parameter(1 / T, nonnegative=True)
    ratio = parameter(2.37 / 0.18, nonnegative=True)
    _rate = turnover * enzyme / (1 + guanyl / kg + adenyl / ka)
    clear_g = flow(source=guanyl, target=gmp, rate=_rate * guanyl / kg, publish_total=True)
    clear_a = flow(source=adenyl, target=amp, rate=ratio * _rate * adenyl / ka, publish_total=True)


active = cell.stock(cytosol, "active_pde9a", U)
route = PdeNine(enzyme=active, guanyl=cgmp, adenyl=camp, gmp=gmp, amp=amp)
# PDE9A forms a 2-chain enzyme. Mature PDE9A counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
pde9a_assembly = homomer(
    "PDE9A", cytosol, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB O76083 (PDE9A), RHEA:16957. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(pde9a_assembly.chain, 0 * U / T, source="No continued supply in this optional activity pulse."),
    degradation(active, 0.05 / T, source="Borrow PDE3B 20 T activity lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *pde9a_assembly.parts)
start.update(pde9a_assembly.start)
