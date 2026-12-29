"""R-HSA-975916. GnT-V adds beta1,6 GlcNAc on the alpha1,6 arm
of unbisected N-glycans. Allow G0 or the alternate-arm GnT-IV product.
Track triantennary isomers separately and count two added GlcNAc per
tetraantennary product. One UDP released per new transfer.

UZH Physiology, Branching of N-linked glycans, estimates late donor
Km around 5-10 mM. Use the high end at the l02_mgat4b 1 mM/U scale.
Assume equal 1 U acceptor midpoints, 1/T limiting turnover and
competition at a single enzyme pool. Compare G0 available to FUT8
and tetraantennary output as Golgi donor supply rises.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_fut8 import g0
from runs.contributions.l02_mgat4b import branched
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class GnTVBranching(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    donor_half = parameter(10 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    _capacity = activity * enzyme * donor / (donor_half + donor) / (half + bi + alternate)
    third = cycle(rate=_capacity * bi,
                  per_cycle=[move(1, bi, tri), move(1, donor, released)], publish_extent=True)
    fourth = cycle(rate=_capacity * alternate,
                   per_cycle=[move(1, alternate, tetra), move(1, donor, released)], publish_extent=True)


active = golgi_stock("active_mgat5")
tri = golgi_stock("g0_triantennary_gntv")
tetra = golgi_stock("g0_tetraantennary")
route = GnTVBranching(enzyme=active, donor=lumen, released=udp, bi=g0,
                      alternate=branched, tri=tri, tetra=tetra)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced delivery at 1 U as for MGAT4B."),
    degradation(active, 0.05 / T, source="Borrow MGAT4B 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, tri: 0 * U, tetra: 0 * U}
