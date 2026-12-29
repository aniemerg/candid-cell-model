"""R-HSA-216040. A second alpha112 contact window after network assembly.

PMC2289033 identifies alpha1beta1 and alpha2beta1 recognition of
a triple-helical collagen IV region distinct from the NC1 and 7S ends.
Apply that accessibility to the homotypic alpha112 network only.
Use one exposed patch per nascent node as a low-occupancy comparison.
The alternative ligands in l02_integrin_iv are still unassembled.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col4a1 import paired
from runs.contributions.l02_collagen7s import SevenSJunction
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_col16a1 import engaged as alpha1
from runs.contributions.l02_col22a1 import engaged as alpha2
from runs.contributions.l03_collagen_iv import collagen


class TypeIVPatch(Component):
    source = (
        "Borrow l02_collagen7s assembly of four NC1 pairs at one "
        "7S node. Allow both beta1 receptor encounters at 2/T. "
        "Retain the same relative exposures as preassembly for "
        "a comparison isolating immobilization and site number."
    )
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


double, node, first, second = states = tuple(
    collagen(label) for label in (
        "paired_end_encounter_112", "first_7s_node_112",
        "node_112_itga1_itgb1_talin", "node_112_itga2_itgb1_talin",
    )
)
parts: tuple[Component, ...] = (
    SevenSJunction(arms=paired, doubles=double, nodes=node).named("alpha112_junction"),
    TypeIVPatch(available=node),
    MatrixContact(receptor=alpha1, matrix=node, bound=first).named("alpha1_network_iv"),
    MatrixContact(receptor=alpha2, matrix=node, bound=second,
                  association=0.5 / (U * T)).named("alpha2_network_iv"),
)
# Vary homotypic NC1 input and compare type II contacts after the
# network delay. Double counts four protomers, each free or occupied
# node eight. Each occupied node retains one talin and one receptor.
# Hepatocyte totals (PMID 35579278) cannot set free contact abundance.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
