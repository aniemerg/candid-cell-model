"""Vary CDH2 shedding at equal APH1A and partner-set supply.
Compare NOTCH1 domain release. Count docked stub in both PS1 and
CDH2 inventories. Each cut gives one cytoplasmic tail and one
membrane remainder, separate fragment balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_aph1a import enzyme
from runs.contributions.l11_tspan15 import stub
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NcadRelease(Component):
    source = (
        "P49768 PMID 16687212 neuronal N-cadherin ADAM10 cleavage "
        "precedes constitutive PS1-dependent cytoplasmic release. "
        "Assume access to the APH1A assembly for TSPAN15-generated "
        "CTF1. Borrow C99 docking and cleavage (1 T each at unit "
        "partners), protect occupied enzyme from turnover and buffer "
        "water. l09_aph1a owns assembly and loss, l09_bace1 allocation. "
        "Stop at CTF2 release without assigning transcriptional effects."
    )
    secretase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * precursor * secretase,
                 per_cycle=[move(1, precursor, occupied), spend(1, secretase)])
    cut = cycle(rate=cleavage * occupied,
                per_cycle=[move(1, occupied, secretase), form(1, tail), form(1, remnant)],
                publish_extent=True)


bound, tail, remnant = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "aph1a_secretase_cdh2_ctf1", "cytosolic_cdh2_ctf2", "cdh2_membrane_remainder",
    )
)
parts: tuple[Component, ...] = (
    NcadRelease(secretase=enzyme, precursor=stub, occupied=bound, tail=tail, remnant=remnant),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
