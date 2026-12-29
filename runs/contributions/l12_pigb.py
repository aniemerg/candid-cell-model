"""Q92521 GO:0120564 IDA 581894, PMID 8861954. PIGB adds Man3 to a
Man2 GPI precursor. Its product still requires further modification before
the l12_pigg acceptor stage. PMID 14699049, mammalian activity assays,
supports using assembled POMT1/2 for the competing protein route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_dolichol import dol_p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MannoseAccess(Component):
    source = "Assume proportional access to one luminal donor cohort per T."
    donor: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)


class MannoseTransfer(Component):
    source = (
        "Each event transfers one residue, releasing one carrier. Assume "
        "rapid carrier return to the DPAGT1-accessible side. Choose matched "
        "1 T conversion at unit supplies to isolate competition."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    target_site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=turnover * active * donor * target_site,
                     per_cycle=[move(1, donor, carrier), move(1, target_site, product)],
                     publish_extent=True)


pigb = cell.stock(cytosol, "er_active_pigb", U)
pomt = cell.stock(cytosol, "er_active_pomt1_pomt2", U)
donor = cell.stock(cytosol, "er_dol_p_man", U)
man2 = cell.stock(cytosol, "er_gpi_man2", U)
man3 = cell.stock(cytosol, "er_gpi_man3", U)
sites = cell.stock(cytosol, "er_protein_o_man_sites", U)
modified = cell.stock(cytosol, "er_protein_o_mannose", U)
gpi = MannoseTransfer(active=pigb, donor=donor, carrier=dol_p, target_site=man2,
                      product=man3).named("pigb_man3")
protein = MannoseTransfer(active=pomt, donor=donor, carrier=dol_p, target_site=sites,
                          product=modified).named("pomt_mannose")
parts: tuple[Component, ...] = (
    MannoseAccess(donor=donor), gpi, protein,
    *(p for enzyme in (pigb, pomt) for p in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady assembled supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow 10 T lifetime from ER PIGG."),
    )),
)
# Add one donor U for a limiting pulse, conserved as donor + man3 + modified.
start: dict[Stock, Quantity] = {
    pigb: 1 * U, pomt: 1 * U, donor: 0 * U, man2: 1 * U, man3: 0 * U, sites: 1 * U, modified: 0 * U,
}
