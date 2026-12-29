"""Golgi initiation makes a new class of acceptors for shared UDP-Gal.

R03 Q10472 384382 (IDA Golgi colocalization), GO:0004653. PMID 8181460,
rat liver core 1 transferase assays show strong glycopeptide dependence.
Restrict the pulse to sites compatible with both GALNT1 and C1GALT1.
Assume available Mn and mature C1GALT1 after COSMC-dependent folding.
Include capped and branched core1 products in site totals. Each step here releases one UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_st3gal1 import core1
from runs.contributions.l12_lactose import GalTransfer, gal
from runs.protein_turnover import synthesis, degradation


class OGalNAcInitiation(Component):
    source = (
        "R03 Q10472 384383, EC 2.4.1.41. Add one alpha-GalNAc to one "
        "accessible protein site. Borrow the downstream GalTransfer "
        "dilute rate scale of 1/T at unit enzyme and donor."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    initiated: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * donor * bare,
        per_cycle=[move(1, donor, udp), move(1, bare, initiated)], publish_extent=True,
    )


galnt1 = golgi_stock("active_galnt1")
c1galt1 = golgi_stock("active_c1galt1")
donor = golgi_stock("udp_galnac")
bare = golgi_stock("unmodified_o_glycan_sites")
initiated = golgi_stock("o_galnac_sites")
initiation = OGalNAcInitiation(active=galnt1, donor=donor, bare=bare, initiated=initiated, udp=udp)
extension = GalTransfer(
    active=c1galt1, donor=gal, acceptor=initiated, product=core1, released=udp,
).named("core1_extension")
parts: tuple[Component, ...] = (
    initiation, extension,
    synthesis(galnt1, 0.05 * U / T, source="Assume steady delivery to the Golgi."),
    degradation(galnt1, 0.05 / T, source="Borrow illustrative B4GALT1 lifetime."),
    synthesis(c1galt1, 0.05 * U / T, source="Assume steady supply after folding."),
    degradation(c1galt1, 0.05 / T, source="Borrow illustrative B4GALT1 lifetime."),
)
# Synthetic unit enzyme and donor pools before an optional site pulse.
start: dict[Stock, Quantity] = {
    galnt1: 1 * U, c1galt1: 1 * U, donor: 1 * U, bare: 0 * U, initiated: 0 * U,
}
