"""Q9Y5Z6, RHEA:53432. Golgi type 1 chain synthesis.

Use the accessible terminal beta-GlcNAc cohort of l12_lactose when
compatible branches and B3GALT1 coexist. A beta1,3-linked product is
distinct from the beta1,4-linked LacNAc used by B3GNT2 and B3GAT1.
No common preference across glycoproteins and lipids is assumed.
Use the donor and acceptor allocations in l12_lactose and l02_b4galt2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l12_lactose import gal, site
from runs.protein_turnover import degradation, synthesis


class TypeOneGalactose(Component):
    source = (
        "PMID 9582303. Apparent UDP-Gal Km 90 µM = 0.09 mM. "
        "At l02_b4galt2 assumed 0.1 mM/U use 0.9 U. Match its "
        "1/T rate at saturating donor and unit enzyme. Acceptor dilute."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(0.9 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * acceptor * donor / (half + donor),
        per_cycle=[move(1, donor, spent), move(1, acceptor, product)],
        publish_extent=True,
    )


active = golgi_stock("active_b3galt1")
type1 = golgi_stock("type1_gal_beta13_glcnac")
parts: tuple[Component, ...] = (
    TypeOneGalactose(active=active, donor=gal, spent=udp, acceptor=site, product=type1),
    synthesis(active, 0 * U / T, source="Optional finite B3GALT1 cohort."),
    degradation(active, 0.05 / T, source="Borrow Golgi 20 T lifetime from B3GNT2."),
)
start: dict[Stock, Quantity] = {active: 0 * U, type1: 0 * U}
