"""Compare GlcNAc incorporation and FUT6 competition with B3GNT8.

For this pulse interpret shared LacNAc as accessible branched N-glycan
ends. Count one of each protein in the pair. Include free and paired
extents when summing UDP released and downstream B4GALT1 acceptors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_b3gnt2 import ChainExtension, enzyme
from runs.contributions.l12_lactose import modified, site
from runs.protein_turnover import degradation, synthesis


class GolgiPairing(Component):
    source = (
        "Q7Z7M8 RHEA:14389. PMID 18826941 co-immunoprecipitation and "
        "activation support association. Assume reversible 1:1 pairing, "
        "1 T encounter and residence at unit abundance, temporary protection "
        "from loss. Share each free form above two pools/T. PMID 15917431 "
        "soluble recombinant mixture Vmax/Km was 9.3-fold over T2 and "
        "160-fold over T8. Treat mixture as paired for relative dilute "
        "transfer rates only. Exact stoichiometry and in-cell gain unknown."
    )
    two: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    t2_access = share(two, capacity=limit * two, grant=proportional)
    t8_access = share(eight, capacity=limit * eight, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * two * eight, per_cycle=[move(1, two, pair), spend(1, eight)])
    release = cycle(rate=dissociation * pair, per_cycle=[move(1, pair, two), form(1, eight)])


active = golgi_stock("active_b3gnt8")
pair = golgi_stock("b3gnt2_b3gnt8_pair")
parts: tuple[Component, ...] = (
    GolgiPairing(two=enzyme, eight=active, pair=pair),
    ChainExtension(active=active, donor=lumen, lacnac=modified, acceptor=site, released=udp,
                   transfer=(9.3 / 160) / (U * U * T)).named("b3gnt8_free"),
    ChainExtension(active=pair, donor=lumen, lacnac=modified, acceptor=site, released=udp,
                   transfer=9.3 / (U * U * T)).named("b3gnt8_paired"),
    synthesis(active, 0 * U / T, source="Optional free Golgi input."),
    degradation(active, 0.05 / T, source="Borrow free B3GNT2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pair: 0 * U}
