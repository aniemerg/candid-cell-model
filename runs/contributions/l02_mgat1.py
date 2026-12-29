"""R-HSA-964768. MGAT1 transfers beta1,2 GlcNAc to the alpha1,3
arm on protein-linked Man5GlcNAc2, distinct from ER Man5-PP-Dol.
PMC3311736 describes the hybrid GnT-III branch. Allow bisection by
the same MGAT3 that consumes G0. Retain five mannoses in this product.

Use the GnT-I sub-mM donor range from UZH Physiology, Branching of
N-linked glycans. Choose 0.1 mM at 1 mM/U as an estimate. Assume
1/(U T) dilute acceptor coefficient at saturating donor. Every
priming or bisection releases one UDP. Compare competing MGAT5
donor availability across Man5 inputs. PMC314010, rabbit GnT-I structure, supports a
UDP-GlcNAc/Mn complex before acceptor engagement. Approximate the
human P26572 donor-competent fraction by rapid metal equilibration.
Assume a buffered basal accessible 100 µM plus explicit Golgi influx
at l09_tmem165's 100 µM/U, with a provisional 100 µM midpoint.
Set basal to zero for an entirely transport-dependent comparison.
Metal is catalytic and enzyme-bound quantities assumed negligible
relative to buffer. Compare MGAT2 input at equal Man5 cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_mgat3 import active as mgat3
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l09_tmem165 import stored
from runs.protein_turnover import degradation, synthesis


class GnTOne(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    manganese: Stock = reads_amount(U)
    basal = parameter(1 * U, nonnegative=True)
    metal_half = parameter(1 * U, within=(0.001, 1000))
    competent = enzyme * (basal + manganese) / (metal_half + basal + manganese)
    half = parameter(0.1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=activity * competent * site * donor / (half + donor),
                  per_cycle=[move(1, donor, released), move(1, site, product)], publish_extent=True)


class BisectHybrid(CoreM3Step):
    source = "PMC3311736. Borrow MGAT3 G0 dilute transfer coefficient 1/(U² T) for the hybrid."


active = golgi_stock("active_mgat1")
m5 = golgi_stock("protein_man5_glcnac2")
primed = golgi_stock("protein_glcnac_man5_glcnac2")
hybrid = golgi_stock("bisected_hybrid_man5")
parts: tuple[Component, ...] = (
    GnTOne(enzyme=active, manganese=stored, donor=lumen, site=m5, product=primed, released=udp),
    BisectHybrid(active=mgat3, donor=lumen, site=primed, product=hybrid, released=udp),
    synthesis(active, 0.05 * U / T, source="Assume balanced delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow MGAT4B 20 T lifetime without mapping liver hours."),
)
start: dict[Stock, Quantity] = {active: 1 * U, m5: 0 * U, primed: 0 * U, hybrid: 0 * U}
