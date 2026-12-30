"""A supplied nuclear U2 core cohort feeds existing recognition routes.

Q86XP3. Human cryo-EM and biochemical work (PMID 36797247) supports
DDX42 on SF3b and on assembling U2 before DDX46 replaces it. Model
one SF3b per RNA-containing core and buffer SF3a and TAT-SF1. ATPase
activity (PMID 16397294) does not establish hydrolysis stoichiometry
during assembly. Assign one illustrative ATP per core engagement,
distinct from downstream branch recognition. Hold DDX42 until DDX46
handoff. Pool availability of U2-bound DDX46 into its existing active
stock, preserving the downstream enzyme convention.

Compare 0.1 vs 1 U DDX42 with matched additional cores and SF3b.
Follow available U2 and U2AF-dependent recruitment. Include both
intermediates in DDX42 and SF3b totals, and assembled intermediate
plus handoff extent with remaining U2 cores. Only free enzyme turns
over. The input excludes preexisting mature U2 and Sm assembly pulses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_prespliceosome import ddx46
from runs.contributions.l04_u2af import free_u2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class U2Maturation(Component):
    source = (
        "PMID 36797247. Assume 1/T steps at unit partners, 2/T access "
        "like B particle assembly, and rapid nucleotide exchange."
    )
    helicase: Stock = reads_amount(U)
    sf3b: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    successor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(helicase, capacity=ceiling * helicase, grant=proportional)
    bind = cycle(rate=capture * helicase * sf3b,
                 per_cycle=[spend(1, helicase), spend(1, sf3b), form(1, bound)])
    assemble = cycle(
        rate=loading * bound * core * atp,
        per_cycle=[spend(1, bound), spend(1, core), move(1, atp, adp), form(1, pi), form(1, assembled)],
        publish_extent=True,
    )
    handoff = cycle(rate=exchange * assembled * successor,
                    per_cycle=[spend(1, assembled), form(1, helicase), form(1, ready)],
                    publish_extent=True)


active = cell.stock(nucleus, "active_ddx42", U)
sf3b = cell.stock(nucleus, "free_sf3b", U)
bound = cell.stock(nucleus, "ddx42_sf3b", U)
core = cell.stock(nucleus, "additional_u2_core", U)
assembled = cell.stock(nucleus, "ddx42_u2_intermediate", U)
route = U2Maturation(helicase=active, sf3b=sf3b, bound=bound, core=core, assembled=assembled,
                     successor=ddx46, ready=free_u2, atp=atp_c, adp=adp_c, pi=phosphate_c).named("ddx42_u2maturation")
# DDX42 (UniProt Q86XP3, RHEA:13065) supplies the nucleus pool read by U2Maturation.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ddx42 = measured_lifetime("DDX42", active)
expression_birth = expression_sources.supply(
    "DDX42", life_ddx42.arrival, life_ddx42.input(0.1 * U / T, 0.1 / T),
    source='Effective active DDX42 supply and nuclear entry.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    life_ddx42.retire(0.1 / T, source="Borrow DDX46 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, sf3b: 0 * U, bound: 0 * U, core: 0 * U, assembled: 0 * U,
}
start.update(expression_birth.start)
parts = (*parts, *life_ddx42.acquisition)
start.update(life_ddx42.start)
