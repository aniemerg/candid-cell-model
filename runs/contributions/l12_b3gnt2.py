"""Q9NY97 GO:0008532 RHEA:14389. PMC7948508 ternary human B3GNT2
structure with lacto-N-neotetraose supports recognition of unmodified
terminal LacNAc. Alternate with B4GALT1 on the same finite glycan ends.
Count site identities separately from cumulative GlcNAc incorporation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_lactose import modified, site
from runs.protein_turnover import degradation, synthesis


class ChainExtension(Component):
    source = (
        "Assume each new terminal GlcNAc can re-enter the shared B4GALT1 "
        "reaction. Pool chain lengths, omit capping. Adopt its matched "
        "1 T rate at unit donor and catalyst. Metal and proton buffered."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    lacnac: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=transfer * active * donor * lacnac,
        per_cycle=[move(1, donor, released), move(1, lacnac, acceptor)],
        publish_extent=True,
    )


enzyme = golgi_stock("active_b3gnt2")
extension = ChainExtension(active=enzyme, donor=lumen, lacnac=modified, acceptor=site, released=udp).named("b3gnt2_chainextension")
supply = synthesis(enzyme, 0.05 * U / T, source="Assume steady supply at one active U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow B4GALT1 model lifetime of 20 T.")
parts: tuple[Component, ...] = (extension, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
