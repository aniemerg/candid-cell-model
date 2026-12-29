"""P36894 RHEA:44880. PMID 15897891 supports ALK3-dependent
SMAD1 activation in the SMAT-1 Sertoli cell line. Assume a compatible
human AMH-responsive context. Count additional uncommitted surface
ALK3 chains separately from preassembled BMP2 units. Use the existing
AMHR2 ligand pulse and the ACVR2A model's one effective receptor mark
and two C-terminal SMAD1 marks. Assume transient receptor contact at
low occupancy alongside ALK2. Compare SMAD4 recruitment with equal
AMH and ALK2 and varied inactive ALK3 input. No extra SMAD1 supply.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acvr2a import BMPTransfer, smad1, smad1_p, atp_c, adp_c
from runs.contributions.l12_amhr2 import bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AmhAlkThree(BMPTransfer):
    source = __doc__ + " Borrow ALK2 rates of 1 and 0.5 per T at unit partners."


free = cell.stock(cytosol, "surface_uncommitted_bmpr1a", U)
active = cell.stock(cytosol, "surface_amh_activated_bmpr1a", U)
parts: tuple[Component, ...] = (
    AmhAlkThree(type_ii=bound, type_i=free, activated=active, substrate=smad1,
                product=smad1_p, atp=atp_c, adp=adp_c),
    Access(pool=free).named("bmpr1a_access"),
    synthesis(free, 0 * U / T, source="Optional pulse of surface ALK3."),
    degradation(free, 0.1 / T, source="Assume 10 T receptor lifetime."),
    degradation(active, 0.1 / T, source="Assume same retirement after activation."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
