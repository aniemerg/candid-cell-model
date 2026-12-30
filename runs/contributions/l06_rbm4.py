"""Q9BWF3, PMID 16260624, human tau reporter and intronic binding
support increased exon 10 inclusion. Resolve reversible binding after
U1 capture as a timing assumption. RBM4-bound precursors can still skip.
Retain SRSF11 repression in both states. Each exit returns U1 and RBM4.
Count the bound state in both factor totals and in precursor equivalents.
4R enters the existing MARK1 translation and track occupancy route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l08_srsf11 as tau
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ExonTen(Component):
    source = (
        "Assume unit encounter and 1 T residence before escape. Double "
        "the inclusion hazard upon binding for illustration. Keep the "
        "same SRSF11 half effect and skip hazard as unbound MAPT."
    )
    free: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    bind = cycle(rate=association * free * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, free)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, substrate), form(1, free)])
    include = cycle(rate=gain * tau.choice.basal * bound * tau.choice.half / (tau.choice.half + repressor),
                    per_cycle=[move(1, bound, four), form(1, free), form(1, u1)], publish_extent=True)
    skip = cycle(rate=tau.choice.basal * bound,
                 per_cycle=[move(1, bound, three), form(1, free), form(1, u1)], publish_extent=True)


free = cell.stock(nucleus, "available_rbm4", U)
bound = cell.stock(nucleus, "mapt_u1_rbm4", U)
parts: tuple[Component, ...] = (
    ExonTen(free=free, substrate=tau.engaged, bound=bound, repressor=tau.factor,
            u1=tau.free_u1, three=tau.three, four=tau.four),
    Access(pool=tau.engaged).named("mapt_u1_access"),
    Access(pool=bound).named("mapt_u1_rbm4_access"),
    Access(pool=free).named("rbm4_access"),
    synthesis(free, 0.05 * U / T, source="Assume balanced nuclear input matching SRSF11."),
    degradation(free, 0.05 / T, source="Borrow SRSF11 free loss."),
)
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}


# RBM4 (UniProt Q9BWF3, GO:0097157) supplies the nucleus pool read by ExonTen.
# UniProt Q9BWF3 subunit annotation supports TNPO3-dependent entry and displacement of RBM4
# by nuclear Ran-GTP. Entry needs the initially empty TNPO3 pool and nuclear Ran-GTP. Count
# each completed chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RBM4", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
