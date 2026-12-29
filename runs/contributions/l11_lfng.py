"""Compare LFNG pulses during POFUT1 delivery to Golgi.

Follow MFNG competition, B4GALT1 extension and UDP release. Each primed
repeat retains its fucose and gains one GlcNAc. No assumption about the
relative sign of effects on different Notch ligands.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l06_mfng import acceptor, intermediate
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class LunaticFringe(Component):
    source = (
        "Q8NES3, RHEA:70531, PMID 30531807. PMC9923780 maps LFNG "
        "modification to selected O-fucosylated EGF repeats on DLL1 "
        "and DLL3. Restrict the pulse to accessible sites shared with "
        "MFNG. Assume equal 1/T unit-input turnover and proportional "
        "allocation above two acceptor pools per T. Buffer metal and H+."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=activity * enzyme * site * donor,
        per_cycle=[move(1, site, primed), move(1, donor, nucleotide)],
        publish_extent=True,
    )


active = golgi_stock("active_lfng")
route = LunaticFringe(enzyme=active, site=acceptor, donor=lumen, primed=intermediate, nucleotide=udp)
supply = synthesis(active, 0 * U / T, source="Pulse only to isolate alternate transfer route.")
loss = degradation(active, 0.05 / T, source="Borrow MFNG 20 T mean lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
