"""P08493. PMC6479974 reports five Gla positions in human MGP
and secretion by chondrocytes. doi:10.1161/CIRCRESAHA.107.166124
supports calcium- and carboxylation-dependent BMP4 binding.
Resolve a fully modified cohort only, without implying necessity
of every site. Assume permissive serine phosphorylation and buffered
extracellular calcium. Do not extrapolate to mineral growth.

In a cartilage pulse without hepatic factor input vary ER reduced
K1 and compare BMP4 receptor capture and GREM1 available to BMP2.
One MGP per stage including one chain per occupied coat slot.
Each completed chain uses five reduced vitamin equivalents and
incorporates five carbons. Include one BMP4 dimer per contact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_crim1 import ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l11_f7_export import Budding, free, ggcx, gas, oxygen, reduced, epoxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class MatrixGlaProcessing(Component):
    source = (
        "Borrow processive GGCX with unit substrate midpoints and "
        "one site/T saturated, five sites per completion. Assume "
        "rapid ER gas equilibration and buffered water."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    finish = cycle(rate=turnover * enzyme * chain / (1 * U + chain) * donor / (1 * U + donor)
                   * oxidant / (1 * U + oxidant) * carbon / (1 * U + carbon),
                   per_cycle=[move(1, chain, ready), move(5, donor, spent), spend(5, carbon), spend(5, oxidant)],
                   publish_extent=True)


chain, ready, loaded, outbound, golgi, outside, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_mgp", "er_mgp_gla5", "copii_mgp", "outbound_mgp", "golgi_mgp", "matrix_mgp", "matrix_mgp_bmp4",
))
parts: tuple[Component, ...] = (
    Access(pool=reduced).named("ggcx_k1_access"),
    synthesis(chain, 0 * U/T, source="Optional luminal MGP after signal removal."),
    MatrixGlaProcessing(enzyme=ggcx, chain=chain, ready=ready, donor=reduced,
                        spent=epoxide, carbon=gas, oxidant=oxygen),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("mgp_export"),
    SurfaceDelivery(arrived=golgi, exposed=outside).named("mgp_secretion"),
    # Match Gremlin 1 T unit capture and residence. Assume masking over contact.
    SkaPairing(first=outside, second=ligand, pair=held, off=1/T).named("mgp_bmp4_capture"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
