"""P22830 EC 4.99.1.1, RHEA:22584 in the biosynthetic direction,
PMID 11175906. Count competent human FECH sites in mature dimers,
with structural Fe-S already present. Only substrate Fe2+ is withdrawn
from l01_niaufx. Buffer two released protons. Follow the fraction of
new heme b destined for the HCCS-accessible intermembrane space.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import iron
from runs.contributions.l03_cyc1 import heme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class HemeFormation(Component):
    source = (
        "P22830. Assume 1/T turnover at saturation and independent "
        "1 U substrate midpoints to resolve competition with Fe-S assembly. "
        "Lump release and transfer across the inner membrane into a 1 T "
        "delay with oxidation state preserved. Carrier identity unresolved."
    )
    enzyme: Stock = reads_amount(U)
    fe: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    insert = cycle(
        rate=turnover * enzyme * fe / (1 * U + fe) * ring / (1 * U + ring),
        per_cycle=[spend(1, fe), spend(1, ring), form(1, product)], publish_extent=True,
    )
    deliver = flow(source=product, target=available, rate=transit * product, publish_total=True)


active = cell.stock(matrix, "competent_fech_sites", U)
ring = cell.stock(matrix, "protoporphyrin_ix", U)
product = cell.stock(matrix, "heme_b", U)
parts: tuple[Component, ...] = (
    HemeFormation(enzyme=active, fe=iron, ring=ring, product=product, available=heme),
    synthesis(active, 0.05 * U / T, source="Assume maintenance of one U loaded sites."),
    # The free-iron route here and the holofrataxin route of
    # l03_fech_frataxin both draw on the ring and on the sites.
    Access(pool=ring).named("l03b_protoporphyrin_ix_access"),
    Access(pool=active).named("l03b_competent_fech_access"),
    # Delivery to the HCCS-accessible pool here and FLVCR1-2 export in
    # l03_flvcr1 both draw on matrix heme b.
    Access(pool=product).named("l03b_matrix_heme_b_access"),
    # Loss of competent sites is owned by l03_fech_bridge, where ABCB7
    # sets how exposed FECH is. At one U ABCB7 it equals the former 0.05/T.
)
# At fixed apo CYC1, pulse protoporphyrin IX. Consumed rings equal
# matrix heme remaining plus deliveries. Each costs one shared iron.
start: dict[Stock, Quantity] = {active: 1 * U, ring: 0 * U, product: 0 * U}
