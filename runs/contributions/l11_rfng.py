"""Radical Fringe diverts Golgi UDP-GlcNAc to B4GALT1 acceptors.

At equal POFUT1 export, vary RFNG and follow residual sites, UDP and
galactosylated product. Count one retained fucose per exported repeat.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l06_mfng import acceptor, intermediate
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class RadicalFringe(Component):
    source = (
        "Q9Y644 RHEA:70531. JBC S0021925819564729 in vitro comparison "
        "of all three Fringes supports shared EGF acceptors, excluding "
        "thrombospondin repeats. Restrict to mutually accessible threonine "
        "sites under LFNG allocation. Borrow MFNG unit rate at 1 U "
        "each, buffering proton and metal. Ligand identity unresolved."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=transfer * enzyme * site * donor,
                  per_cycle=[move(1, site, extended), move(1, donor, nucleotide)], publish_extent=True)


active = golgi_stock("active_rfng")
parts: tuple[Component, ...] = (
    RadicalFringe(enzyme=active, site=acceptor, donor=lumen, extended=intermediate, nucleotide=udp),
    synthesis(active, 0 * U / T, source="Optional RFNG pulse during repeat export."),
    degradation(active, 0.05 / T, source="Assume same 20 T lifetime as MFNG."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
