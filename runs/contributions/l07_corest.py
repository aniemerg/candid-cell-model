"""Optional CoREST access to the same H3K27ac cohort used by NuRD.

R03 CPX-9065 Description and roster (ECO:0005546, paralogy) suggest
RCOR1:HDAC2:KDM1A with FAD. Count preassembled active nuclear complexes.
No KDM1A reaction on the K27 methyl pool. No locus targeting is established
here, so the reference assigns no eligible targets. Set eligibility to
one for a fully accessible comparison, following BRD4 and Pol II loading.

doi:10.7554/eLife.57663, nucleosome assays (100 nM substrate), H3K27ac
V/E 0.093 vs 0.0077 per minute for HDAC1-CoREST vs HDAC1-NuRD. Borrow
only their ratio relative to the illustrative NuRD rate 0.4/(U T), a
hypothesis across paralogs and concentrations. Model low occupancy with
a shared access limit. Count sites, with water and acetate untracked.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs import protein_turnover as pt
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class CorestErasure(Component):
    source = "CPX-9065 and eLife 57663. Effective access scales a well-mixed site pool."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    eligibility = parameter(0, nonnegative=True)
    activity = parameter((0.4 * 0.093 / 0.0077) / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(substrate, capacity=ceiling * substrate, grant=proportional)
    erase = flow(
        source=substrate, target=available,
        rate=eligibility * activity * enzyme * substrate, publish_total=True,
    )


corest = cell.stock(nucleus, "rcor1_hdac2_corest", U)
start: dict[Stock, Quantity] = {corest: 0.1 * U}
supply = pt.synthesis(
    corest, 0.01 * U / T, source="Assume assembly and import replace 10% of initial stock per T.",
)
loss = pt.degradation(corest, 0.1 / T, source="Assume mean active lifetime 10 T.")
eraser = CorestErasure(enzyme=corest, substrate=acetylated, available=unmarked)
parts: tuple[Component, ...] = (supply, loss, eraser)
