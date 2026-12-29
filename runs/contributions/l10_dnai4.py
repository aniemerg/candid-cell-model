"""Optional I1/f arm maturation in the l12_spokes motile context.

Q5VTH9 GO:0070286 and GO:0005858. PMCID PMC8754002 summarizes vertebrate
DNAI4 dependence of inner arm I1/f assembly (Zhang et al. 2019). Restrict
the effect to a supplied I1 cohort. Mature units add to the pooled motor
readout, independently of preexisting arms. Assume immediate ciliary
delivery after cytosolic assembly and one functional DNAI4 allotment per
available complementary set. Neither stoichiometry nor beat frequency
is inferred. Set l12_spokes.supply to its zero default for this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_spokes import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InnerArmMaturation(Component):
    source = (
        "Assume 1 T assembly at 1 U DNAI4, faster than 20 T motor lifetime. "
        "Reserve both partners irreversibly. l12_spokes owns assembled loss."
    )
    intermediate: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    available = share(intermediate, capacity=ceiling * intermediate, grant=proportional)
    assemble = cycle(
        rate=association * intermediate * complement,
        per_cycle=[spend(1, intermediate), spend(1, complement), form(1, active)],
        publish_extent=True,
    )


dnai4 = cell.stock(cytosol, "free_dnai4", U)
partners = cell.stock(cytosol, "i1_arm_complement", U)
assembly = InnerArmMaturation(intermediate=dnai4, complement=partners, active=motor)
parts: tuple[Component, ...] = (
    assembly,
    synthesis(dnai4, 0 * U / T, source="Closed pulse unless sustained expression specified."),
    degradation(dnai4, 0.05 / T, source="Borrow assembled arm loss scale for free DNAI4."),
)
# In the motile scenario vary DNAI4 at 1 U partner sets. Track motor and beat hydrolysis.
start: dict[Stock, Quantity] = {dnai4: 0 * U, partners: 0 * U}
