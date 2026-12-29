"""Q8WXI4-2 RHEA:16645 PMID 22897136. Select cytosolic ACOT11
activity in an adipocyte cohort with palmitoyl-CoA accessible to
CPT1 and ACSL1. Do not mix matrix acyl-CoA or free CoA across
compartments. Water and protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_pnpla2 import acyl_c, coa, palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcylReturn(Component):
    source = (
        "Q8WXI4. Assume half response at 1 U and 1/T maximum "
        "turnover so hydrolysis at unit substrate matches the unit "
        "PNPLA2 lipolysis scale. No transfer from short-chain kinetics."
    )
    enzyme: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * thioester / (1 * U + thioester),
        per_cycle=[spend(1, thioester), form(1, acid), form(1, free)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_acot11_isoform2", U)
parts: tuple[Component, ...] = (
    AcylReturn(enzyme=active, thioester=acyl_c, acid=palmitate, free=coa),
    synthesis(active, 0 * U / T, source="Optional adipocyte enzyme pulse."),
    degradation(active, 0.1 / T, source="Borrow ACSL1 model lifetime of 10 T."),
)
# At equal TAG compare CPT1 transfer. A full ACSL1-ACOT11 cycle
# restores free palmitate and CoA while consuming ATP to AMP and PPi.
start: dict[Stock, Quantity] = {active: 0 * U}
