"""R03 Q8N8R3 547037 and 547044. Rows 547034-36 specifically exclude
carnitine transport. Human SLC25A29 reconstituted in liposomes supports
both uniport and exchange, https://pmc.ncbi.nlm.nih.gov/articles/PMC4036346/.
Select energized net inward uniport plus reversible Arg/Lys exchange.
Buffer membrane potential. A cytosolic lysine pulse now competes with
Arg entry and can feed matrix AASS or KARS1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_aass import lysine
from runs.contributions.l03_rars2 import arginine as arg_m
from runs.contributions.l06_arg1 import arginine as arg_c
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasicAminoAcidEntry(Component):
    source = (
        "PMID 24652292. Borrow approximate reconstituted human transport "
        "Km values 0.4 and 0.7 mM for Arg and Lys. Assume 1 U maps "
        "to 0.4 mM on either side, shared site and equal capacity. "
        "Set maximal turnover 1/T to retain 0.5 U/T at unit Arg "
        "and carrier without competing ligand. Partition by internal "
        "occupancy, omitting silent homoexchange."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    arg_half = parameter(1 * U)
    lys_half = parameter(1.75 * U)
    turnover = parameter(1 / T, nonnegative=True)
    _arg = outside / arg_half
    _lys = exported / lys_half
    _arg_m = inside / arg_half
    _lys_m = counter / lys_half
    _available = turnover * carrier / (1 + _arg + _lys) / (1 + _arg_m + _lys_m)
    lysine_entry = flow(source=exported, target=counter,
                        rate=_available * _lys, publish_total=True)
    reverse = cycle(rate=_available * _lys * _arg_m,
                    per_cycle=[spend(1, exported), spend(1, inside), form(1, counter), form(1, outside)],
                    publish_extent=True)
    uniport = flow(source=outside, target=inside, rate=_available * _arg, publish_total=True)
    exchange = cycle(rate=_available * _arg * _lys_m,
                     per_cycle=[spend(1, outside), spend(1, counter), form(1, inside), form(1, exported)],
                     publish_extent=True)


active = cell.stock(matrix, "active_slc25a29", U)
lys_c = cell.stock(cytosol, "lysine", U)
transport = BasicAminoAcidEntry(carrier=active, outside=arg_c, inside=arg_m,
                                counter=lysine, exported=lys_c)
supply = synthesis(active, 0.05 * U / T, source="Assume steady carrier insertion at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative SLC25A20 lifetime of 20 T.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Net matrix Lys delivery = lysine_entry + reverse - exchange.
# Total matrix basic amino acid gain counts only the two uniports.
start: dict[Stock, Quantity] = {active: 1 * U, lys_c: 0 * U}
