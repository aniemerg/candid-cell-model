"""Compare LacdiNAc and LacNAc output for the same peptide pulse.

Count both LacdiNAc forms in the B4GALT1 peptide balance. Each end
diverted spares UDP-Gal and uses one UDP-GalNAc shared with GALNT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_b4galt1 import substrate
from runs.contributions.l12_lactose import GalTransfer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LacdiNAcTransfer(GalTransfer):
    source = (
        "Q6L9W6 RHEA:20493 PMID 12966086. PMID 16728562 human gastric "
        "surface mucous cells. Assume a compatible secretory N-glycan "
        "with one accessible GlcNAc. Substitute UDP-GalNAc for UDP-Gal "
        "in the shared transfer equation, borrowing B4GALT1 unit-input "
        "rate of 1/T and buffering H+. Exclude separate LH substrates."
    )


class LacdiNAcExit(Component):
    source = "Assume the same 2 T Golgi residence as the LacNAc cohort."
    cargo: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    secrete = flow(source=cargo, target=outside, rate=dispatch * cargo, publish_total=True)


active = golgi_stock("active_b4galnt3")
product = golgi_stock("secretory_glycopeptide_lacdinac")
released = cell.stock(cytosol, "secreted_glycopeptide_lacdinac", U)
parts: tuple[Component, ...] = (
    LacdiNAcTransfer(active=active, donor=donor, acceptor=substrate, product=product, released=udp),
    LacdiNAcExit(cargo=product, outside=released),
    synthesis(active, 0 * U / T, source="Optional gastric mucous cohort."),
    degradation(active, 0.05 / T, source="Borrow B4GALT1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U, released: 0 * U}
