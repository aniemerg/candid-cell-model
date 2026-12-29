"""R03 Q8N8R3 547037 and 547044. Rows 547034-36 specifically exclude
carnitine transport. Human SLC25A29 reconstituted in liposomes supports
both uniport and exchange, https://pmc.ncbi.nlm.nih.gov/articles/PMC4036346/.
Follow the initial inward Arg pulse with buffered membrane potential,
ignoring outward Arg and re-entry of exported lysine. Cytosolic ARG1
and RARS1 and matrix AASS and KARS1 already share both input stocks.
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
        "Q8N8R3. Assume dilute ligands and exchange bias at unit matrix "
        "lysine. Model two mutually exclusive modes with pooled encounter "
        "rate 0.5/T at unit carrier, borrowed from matrix pyruvate entry."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    rate = parameter(0.5 / (U * T), nonnegative=True)
    _incoming = rate * carrier * outside
    _fraction = counter / (counter + 0.5 * U)
    uniport = flow(source=outside, target=inside, rate=_incoming * (1 - _fraction), publish_total=True)
    exchange = cycle(rate=_incoming * _fraction,
                     per_cycle=[spend(1, outside), spend(1, counter), form(1, inside), form(1, exported)],
                     publish_extent=True)


active = cell.stock(matrix, "active_slc25a29", U)
lys_c = cell.stock(cytosol, "lysine", U)
transport = BasicAminoAcidEntry(carrier=active, outside=arg_c, inside=arg_m,
                                counter=lysine, exported=lys_c)
supply = synthesis(active, 0.05 * U / T, source="Assume steady carrier insertion at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative SLC25A20 lifetime of 20 T.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Track only exported lysine and use the existing optional cytosolic Arg pulse.
start: dict[Stock, Quantity] = {active: 1 * U, lys_c: 0 * U}
