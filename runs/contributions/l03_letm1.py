"""O95202 RHEA:72199. Human LETM1 reconstitution PMID 24344246
supports electroneutral 1 Ca/2 H exchange. Proteoliposome uptake
Km 27 micromolar and Vmax 21 pmol/s/microgram (UniProt O95202).
These characterize transport into liposomes. Do not assign absolute
mitochondrial capacity from protein mass or infer physiological direction.
Use the shared IMS pool supplied by VDAC pores.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_uniporter import matrix_calcium, calcium
from runs.contributions.l03_slc8b1 import transport as other
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LetmExchange(Component):
    source = (
        "For the illustrative saturation scale let 1 U free Ca correspond "
        "to 27 micromolar on both faces with equal effective volumes. "
        "Assume symmetric intrinsic Ca affinity. Share SLC8B1's buffered "
        "outer/inner proton activity ratio. Normalize the outward weight "
        "to unity at the reference ratio of two. Choose 0.5/T per "
        "carrier so outward flux at one U matrix Ca and no outside Ca "
        "matches GHITM. No electrical debit or inferred potassium flux."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    _exit = inside * other.outer_h * other.outer_h * 0.25
    _entry = outside * 0.25
    _common = turnover * carrier / (half + _exit + _entry)
    release = flow(source=inside, target=outside, rate=_common * _exit, publish_total=True)
    uptake = flow(source=outside, target=inside, rate=_common * _entry, publish_total=True)


active = cell.stock(matrix, "active_inner_membrane_letm1", U)
transport = LetmExchange(carrier=active, inside=matrix_calcium, outside=calcium)
parts: tuple[Component, ...] = (
    transport,
    synthesis(active, 0.1 * U / T, source="Balance a unit competent membrane cohort."),
    degradation(active, 0.1 / T, source="Borrow GHITM 10 T residence."),
    # Retirement here and Thr192 marking in l03_letm1_pink1 both draw.
    Access(pool=active).named("active_letm1_access"),
)
# At fixed MCU loading vary turnover and compare SERCA access.
# Before allocation zero net at outside Ca = H ratio squared times
# matrix Ca. Net buffered H entry is twice release minus twice uptake.
start: dict[Stock, Quantity] = {active: 1 * U}
