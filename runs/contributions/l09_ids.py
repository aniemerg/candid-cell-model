"""Treat the one synthetic NAGPA cargo pulse as IDS for this comparison.

PMID 12393174 reports mannose-6-phosphate receptor uptake of recombinant
IDS in neuronal and glial cultures. Borrow receptor compatibility only.
Assume both sorted forms mature equally after delivery. Thus the Golgi
diester and monoester outputs are transit pools. Their sum plus active
and retired IDS counts all delivered and in-transit hydrolase equivalents.
This pulse is the only supply of IDS. No concurrent implicit synthesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_nagpa import diester, monoester
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IDSDelivery(Component):
    source = (
        "R03 P22304 GO:0043202. Lump transport, glycan processing and "
        "activation into one 1 T mean transit, chosen to resolve a lag "
        "within the 4 T example. Track enzyme equivalents, not tag fate."
    )
    covered: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    receive_covered = flow(source=covered, target=active, rate=arrival * covered, publish_total=True)
    receive_exposed = flow(source=exposed, target=active, rate=arrival * exposed, publish_total=True)


class TerminalHydrolysis(Component):
    source = (
        "R03 P22304 GO:0004423 IDA 205644 and Essentials of Glycobiology "
        "NCBI Bookshelf NBK453095, Table 44.2. IDS removes terminal "
        "2-sulfate before alpha-L-iduronidase (IDUA) removes iduronate. "
        "Assume excess water, permissive pH and calcium. Borrow the "
        "illustrative 1/(U T) low-load scale of lysosomal HexB."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, chain), form(1, released)],
        publish_extent=True,
    )


ids = cell.stock(lysosome, "active_ids", U)
idua = cell.stock(lysosome, "active_idua", U)
sulfated = cell.stock(lysosome, "terminal_iduronate_2_sulfate", U)
exposed = cell.stock(lysosome, "terminal_iduronate", U)
shortened = cell.stock(lysosome, "idua_trimmed_chains", U)
sulfate = cell.stock(lysosome, "free_sulfate", U)
iduronate = cell.stock(lysosome, "free_iduronate", U)
delivery = IDSDelivery(covered=diester, exposed=monoester, active=ids)
desulfation = TerminalHydrolysis(
    enzyme=ids, substrate=sulfated, chain=exposed, released=sulfate,
).named("ids_desulfation")
cleavage = TerminalHydrolysis(
    enzyme=idua, substrate=exposed, chain=shortened, released=iduronate,
).named("idua_cleavage")
ids_loss = degradation(ids, 0.1 / T, source="Assume 10 T mean active lifetime as for HexB.")
supply = synthesis(idua, 0.1 * U / T, source="Assume separate steady IDUA delivery at 1 U.")
loss = degradation(idua, 0.1 / T, source="Assume 10 T mean active lifetime as for HexB.")
parts: tuple[Component, ...] = (delivery, desulfation, cleavage, ids_loss, supply, loss)
# Follow newly arriving IDS against one synthetic unit of sulfated chains.
start: dict[Stock, Quantity] = {
    ids: 0 * U, idua: 1 * U, sulfated: 1 * U, exposed: 0 * U,
    shortened: 0 * U, sulfate: 0 * U, iduronate: 0 * U,
}
