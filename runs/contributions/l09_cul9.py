"""Q8IWT3 and PMID 24793696. Mammalian CUL9-dependent
ubiquitination and turnover of survivin. Restrict to free BIRC5
before chromosomal passenger complex assembly. The resulting CPC
feeds shared H3T3ph capture, SUMO editing and KLHL13 relocation.
Keep previously assembled complexes protected.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_ube2f import CullinActivation, loaded, free as idle
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_klhl13 import chromosomal
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cul9Activation(CullinActivation):
    source = (
        "Revise R-HSA-8956031 E2 assignment per doi:10.1038/s41594-024-01257-y. "
        "Human U2OS and recombinant CUL9-RBX1 data support UBE2F over UBE2M. "
        "Count individual K1881 sites in preassembled hexamers. Assume "
        "independent sites and one NEDD8 required per BIRC5-competent site. "
        "Borrow CUL5 capture 2/(U T), escape and transfer 1/T each."
    )


class PassengerCompletion(Component):
    source = (
        "PMID 20705812. One survivin plus an INCENP, Borealin "
        "and Aurora B kit per functional CPC, consistent with "
        "l07_haspin. Pool localization with assembly. Assume 1 T "
        "at unit partner as for one donor-package CRL transfer. "
        "Ignore free kit turnover during this optional mitotic pulse."
    )
    client: Stock = reads_amount(U)
    kit: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=rate * client * kit,
                     per_cycle=[move(1, client, assembled), spend(1, kit)], publish_extent=True)


client, kit, active, tagged, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "free_birc5", "incenp_cdca8_aurkb_kit", "active_cul9_rbx1_sites",
        "tagged_birc5", "proteasome_birc5", "birc5_peptide_equivalents",
    )
)
precursor = cell.stock(cytosol, "unneddylated_cul9_rbx1_sites", U)
bound = cell.stock(cytosol, "cul9_rbx1_ube2f_nedd8", U)
parts: tuple[Component, ...] = (
    PassengerCompletion(client=client, kit=kit, assembled=chromosomal),
    Access(pool=client).named("free_birc5_access"),
    Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("cul9_birc5"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_birc5"),
    Process(bound=occupied, free=free, products=products).named("process_birc5"),
    Cul9Activation(loaded=loaded, free=idle, nascent=precursor, docked=bound, active=active),
    Access(pool=bound).named("cul9_ube2f_access"),
    synthesis(precursor, 0 * U / T, source="Optional mitotic pulse, six sites per CUL9 hexamer."),
    degradation(active, 0.1 / T, source="Borrow CRL3 active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, kit, active, tagged, occupied, products, precursor, bound)}
