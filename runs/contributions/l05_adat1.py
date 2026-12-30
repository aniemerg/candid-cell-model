"""Nuclear A37 editing before delivery to cytosolic AARS1.

Reactome R-HSA-6782336 places the hydrolysis in the nucleoplasm.
PMC17704 supports human ADAT1 recognition of folded tRNA-Ala. Pulse
eligible A37 molecules with other maturation complete. Buffer water and
count released ammonia after assumed rapid nucleocytosolic equilibration
and protonation. Leave optional subsequent I37 methylation unresolved.

Compare positive capture with zero capture. As in l05_pus7 both forms
can exit and enter the same AARS1 pool with equal competence. Any delay
comes from occupancy. Count incoming RNA in free, bound, edited and
cumulative exports. Each editing event releases one nitrogen equivalent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_aars1 import free
from runs.contributions.l12_upb1 import ammonium
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class AlanineEditing(Component):
    source = (
        "Borrow PUS7's 1/T capture at unit free enzyme and 1 T mean "
        "residence and export times. Protect bound enzyme from loss. "
        "Share free enzyme up to 3/T as in PUS7."
    )
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    capture = cycle(rate=binding * enzyme * incoming,
                    per_cycle=[move(1, enzyme, bound), spend(1, incoming)])
    deaminate = cycle(rate=turnover * bound,
                      per_cycle=[move(1, bound, enzyme), form(1, edited), form(1, nitrogen)],
                      publish_extent=True)
    bypass = flow(source=incoming, target=trna, rate=transit * incoming, publish_total=True)
    export = flow(source=edited, target=trna, rate=transit * edited, publish_total=True)


active = cell.stock(nucleus, "free_adat1", U)
incoming = cell.stock(nucleus, "ala_trna_a37", U)
bound = cell.stock(nucleus, "adat1_bound_trna_ala", U)
edited = cell.stock(nucleus, "ala_trna_i37", U)
reaction = AlanineEditing(enzyme=active, incoming=incoming, bound=bound,
                          edited=edited, nitrogen=ammonium, trna=free)
# ADAT1 (UniProt Q9BUB4, RHEA:50968) supplies the nucleus pool read by AlanineEditing.
# Fold the cytosolic chain before nuclear entry. Assume one available site per mature chain,
# with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ADAT1", active, 0.1 * U / T,
    source='Assume steady import at 1 U free ADAT1.',
    route="nuclear_folding", existing_message=True,
)
loss = degradation(active, 0.1 / T, source="Borrow free PUS7 lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {active: 1 * U, incoming: 0 * U, bound: 0 * U, edited: 0 * U}
start.update(expression_birth.start)
