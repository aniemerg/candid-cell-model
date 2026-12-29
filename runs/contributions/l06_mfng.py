"""Follow O-fucosylated EGF repeats through two Golgi transfers.

Supply 1 U acceptor with a luminal UDP-GlcNAc pulse. Vary MFNG activity
and follow galactosylated repeats and the existing lactose reaction.
The three repeat states conserve the input. Each transfer releases UDP.
No receptor-level signaling effect is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_lactose import free, gal
from runs.protein_turnover import degradation, synthesis


class RepeatExtension(Component):
    source = (
        "O00587 row 18633 (IDA) and PMID 11707585, CHO cell studies "
        "place B4GALT1 downstream of Fringe. Select accessible O-fucose "
        "on EGF repeats. Assume the available short Golgi B4GALT1 form "
        "can act here. Keep these sites separate from repeating LacNAc. "
        "Match l12_b3gnt2's synthetic 1/T fractional transfer at unit "
        "enzyme and donor. Metal and proton availability buffered."
    )
    mfng: Stock = reads_amount(U)
    galt: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    fucosylated: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extension = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=activity * mfng * fucosylated * glcnac,
        per_cycle=[move(1, fucosylated, intermediate), move(1, glcnac, udp)],
        publish_extent=True,
    )
    finish = cycle(
        rate=extension * galt * intermediate * gal,
        per_cycle=[move(1, intermediate, product), move(1, gal, udp)],
        publish_extent=True,
    )


active = golgi_stock("active_mfng")
acceptor = golgi_stock("egf_o_fucose")
intermediate = golgi_stock("egf_glcnac_fucose")
product = golgi_stock("egf_gal_glcnac_fucose")
route = RepeatExtension(
    mfng=active, galt=free, glcnac=lumen, gal=gal, udp=udp,
    fucosylated=acceptor, intermediate=intermediate, product=product,
)
supply = synthesis(active, 0.05 * U / T, source="Assume steady delivery at 1 U active MFNG.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic B4GALT1 turnover.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, acceptor: 0 * U, intermediate: 0 * U, product: 0 * U}
