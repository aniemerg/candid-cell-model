"""Q8N9F0 RHEA:14165. Choose ER-associated NAT8L in the HEK293T
study PMID 21936773, assuming access from the cytosol. Other
localizations including mitochondrial membrane (PMID 19524112)
are outside this comparison. Intracellular ASPA access conditional
on coexpression, with no intercellular NAA shuttle implied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_aspg import asp
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l12_aspa import naa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AspartateAcetylation(Component):
    source = (
        "PMID 26550943 soluble fusion protein. Borrow Km values for "
        "membrane-bound enzyme as sensitivity scales only. At a local "
        "100 micromolar/U, aspartate 0.16 mM gives 1.6 U and acetyl-CoA "
        "3.1 micromolar gives 0.031 U. Assume separable saturation, "
        "one transfer per T at saturation and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_asp = parameter(1.6 * U, nonnegative=True)
    half_donor = parameter(0.031 * U, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * substrate / (half_asp + substrate)
             * acetyl / (half_donor + acetyl),
        per_cycle=[move(1, substrate, product), move(1, acetyl, free)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_bound_aspnat", U)
route = AspartateAcetylation(enzyme=active, substrate=asp, acetyl=donor, free=coa, product=naa)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional active cohort without replenishment."),
    degradation(active, 0.05 / T, source="Illustrative 20 T lifetime exceeds initial transfer."),
)
# Compare unit ASPNAT with absence. Per ASPNAT + ASPA round, regain
# one aspartate and recover one acetate and one CoA from acetyl-CoA.
start: dict[Stock, Quantity] = {active: 0 * U}
