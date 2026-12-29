"""Golgi membrane processing of one optional alpha-dystroglycan cohort.

Use cytosol bookkeeping and membrane state labels as in l11_copii.
One U counts one core-M3 acceptor site on one receptor. CPX-7722
ComplexTab 1163 (physical interaction, GO:0000139) gives unresolved
(0) multiplicities. Count active sets without inferring subunit ratios.
At reference donor availability each stage takes order 1 T, a modeling
choice comparable with the existing 2 T dispatch delay. Assume both
active pools turn over slowly (20 T lifetimes) at balanced 1 U starts.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DystroglycanLinker(Component):
    source = (
        "CPX-7722 Description, tandem ribitol phosphate then xylose. "
        "PMID 27130732, recombinant TMEM5 transfer from UDP-Xyl to human "
        "alpha-DG fusion protein. Lump all three transfers, approximating "
        "response to each donor as linear over the pulse."
    )
    active: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ribitol: Stock = reads_amount(U)
    xylose: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    attach = cycle(
        rate=activity * active * acceptor * ribitol * xylose,
        per_cycle=[spend(1, acceptor), spend(2, ribitol), spend(1, xylose),
                   form(2, cmp), form(1, udp), form(1, linked)],
        publish_extent=True,
    )


class MatriglycanExtension(Component):
    source = (
        "PMID 27130732 supports downstream B4GAT1 and LARGE action. "
        "Pool both activities and a complete donor allotment per receptor. "
        "Assume sufficient extension confers ligand competence, leaving "
        "repeat count, actual ligand binding and alternative fates unresolved."
    )
    active: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    donors: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=activity * active * linked * donors,
        per_cycle=[spend(1, linked), spend(1, donors), form(1, ready)],
        publish_extent=True,
    )


def golgi_stock(name: str) -> Stock:
    return cell.stock(cytosol, "golgi_" + name, U)


linker = golgi_stock("active_fktn_fkrp_rxylt1")
extension = golgi_stock("active_b4gat1_large_capacity")
acceptor = golgi_stock("dystroglycan_core_m3")
ribitol = golgi_stock("cdp_ribitol")
xylose = golgi_stock("udp_xylose")
cmp = golgi_stock("cmp")
udp = golgi_stock("udp")
linked = golgi_stock("xylosylated_dystroglycan")
donors = golgi_stock("matriglycan_donor_allotments")
ready = golgi_stock("ligand_competent_dystroglycan")

attach = DystroglycanLinker(active=linker, acceptor=acceptor, ribitol=ribitol,
                            xylose=xylose, cmp=cmp, udp=udp, linked=linked)
extend = MatriglycanExtension(active=extension, linked=linked, donors=donors, ready=ready)
# Count competent arrivals via expose.total before identity merges into surface cargo.
delivery = cargo.SurfaceDelivery(arrived=ready, exposed=cargo.surface).named("dystroglycan_delivery")
parts: tuple[Component, ...] = (
    attach, extend, delivery,
    synthesis(linker, 0.05 * U / T, source="Effective Golgi CPX-7722 assembly."),
    degradation(linker, 0.05 / T, source="Loss of functional linker sets."),
    synthesis(extension, 0.05 * U / T, source="Effective Golgi extension machinery arrival."),
    degradation(extension, 0.05 / T, source="Loss of extension capacity."),
)
# Supply a 1 U core-M3 pulse to follow the two-CDP-ribitol cost per arrival.
start: dict[Stock, Quantity] = {
    linker: 1 * U, extension: 1 * U, acceptor: 0 * U, ribitol: 2 * U,
    xylose: 1 * U, cmp: 0 * U, udp: 0 * U, linked: 0 * U, donors: 1 * U, ready: 0 * U,
}
