"""Q15118 RHEA:23052. Focus on inhibitory E1 alpha site 1.
PMID 11486000 compared recombinant human single-site substrates
in phosphate buffer and found comparable PDK1 and PDK4 rates at
site 1. PMID 11485553 supports site 3 specifically for PDK1.
Track nested site occupancy as a coarse approximation.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter
from runs.contributions.l03_pdk4 import PDK4Inhibition, acetyl_coa, nadh, pdc, phosphorylated
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l03_pdk4_second import SecondMark, double, pdp1, pdp2, complex_pool, mg, matrix_calcium, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PDK1Inhibition(PDK4Inhibition):
    source = (
        "PDK1 associated with PDC. Borrow PDK4's illustrative 0.3/T "
        "at 3 U ATP and 1 U active kinase. Use shared active PDC "
        "allocation with SIRT4. Buffer protons. PMID 9405293 measured "
        "PDK1 stimulated 20% by NADH alone and nearly 200% by NADH with "
        "acetyl-CoA, so gain 0.2 from NADH and 1.8 more when both are "
        "saturating, a threefold ceiling. PDK4 keeps its own twofold "
        "NADH response in l03_pdk4."
    )
    nadh_gain = parameter(0.2, nonnegative=True)
    acetyl_gain = parameter(1.8, nonnegative=True)


class ThirdMark(SecondMark):
    source = (
        "Use the PDK4 second-hit coefficient for an optional PDK1 "
        "third hit on doubly marked sites. Borrow the same multisite "
        "PDP2 reduction and calcium-sensitive PDP1 recovery. PMID "
        "14644048 supports random PDP1 removal. Lump the remaining "
        "two marks into the double pool irrespective of order."
    )


triple = cell.stock(matrix, "pdc_pdha1_three_phosphates", U)
active = cell.stock(matrix, "pdc_bound_pdk1", U)
route = PDK1Inhibition(kinase=active, active=pdc, inactive=phosphorylated, atp=atp_m,
                       adp=adp_m, reduced=nadh, acetyl=acetyl_coa)
parts: tuple[Component, ...] = (
    route,
    ThirdMark(kinase=active, one=double, two=triple, donor=atp_m, spent=adp_m,
              free=pdp1, bound=complex_pool, magnesium=mg, calcium=matrix_calcium,
              second=pdp2, pi=phosphate),
    Access(pool=double).named("pdc_double_access"),
    synthesis(active, 0 * U / T, source="Conditional kinase pulse, no replacement."),
    degradation(active, 0.05 / T, source="Borrow illustrative PDK4 loss scale."),
)
# With fixed PDK4 compare unit PDK1 to absence during pyruvate entry.
# One ATP per event. The third hit retains inhibited PDC and requires
# one extra phosphate removal before reactivation by PDP1 or PDP2.
start: dict[Stock, Quantity] = {active: 0 * U, triple: 0 * U}
