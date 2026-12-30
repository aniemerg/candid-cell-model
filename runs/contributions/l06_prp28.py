"""A U1-resolved branch of major pre-B assembly.

Reserve one U1 and one tri-particle together. Add held to both inventories.
Compare DDX23 activity at equal starting protein and follow free U1 and
recognition totals. These count repeat recognition, not new messages.
As in l04_u46, particle dynamics do not process RNA itself.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l04_u1 as early, l04_prespliceosome as a, l04_u46 as major
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class JoinMajor(Component):
    source = (
        "CPX-26429 Identifiers and Description, PDB 6QX9. Estimate overlap "
        "by mass action of early recognition and A-like signal at the same "
        "locus. Transfer U1 out of exchangeable occupancy while committed. "
        "Competes with exchange and unresolved l04_u46 recruitment."
    )
    recognized: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ceiling = parameter(8 / T, nonnegative=True)
    allocation = share(recognized, capacity=ceiling * recognized, grant=proportional)
    association = parameter(2 / (U * U * T), nonnegative=True)
    join = cycle(
        rate=association * recognized * signal * tri,
        per_cycle=[spend(1, recognized), spend(1, tri), form(1, held)], publish_extent=True,
    )


class Prp28Exchange(Component):
    source = (
        "Human pre-B and B cryo-EM, doi:10.1038/s41422-018-0094-7. "
        "Prp28-dependent remodeling releases U1. Treat committed as pooled "
        "later residence for this branch. Assume one ATP turnover per "
        "exchange, nuclear access to cytosolic adenylates and implicit "
        "phosphate disposal. Factor remains available."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    allocation = share(tri, capacity=ceiling * tri, grant=proportional)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=activity * enzyme * held * atp,
        per_cycle=[move(1, held, committed), form(1, available), move(1, atp, adp)],
        publish_extent=True,
    )


held = cell.stock(nucleus, "major_pre_b_with_u1", U)
enzyme = cell.stock(nucleus, "active_ddx23", U)
actb = JoinMajor(recognized=early.actb_u1, signal=a.actb_a, tri=major.tri, held=held).named("actb_pre_b")
aldh2 = JoinMajor(recognized=early.aldh2_u1, signal=a.aldh2_a, tri=major.tri, held=held).named("aldh2_pre_b")
exchange = Prp28Exchange(enzyme=enzyme, tri=major.tri, held=held, committed=major.pre_b,
                         available=early.free_u1, atp=atp_c, adp=adp_c)
# DDX23 (UniProt Q9BUQ8, RHEA:13065) supplies the nucleus pool read by Prp28Exchange.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ddx23 = measured_lifetime("DDX23", enzyme)
expression_birth = expression_sources.supply(
    "DDX23", life_ddx23.arrival, life_ddx23.input(0.05 * U / T, 0.1 / T),
    source='Effective nuclear delivery of competent DDX23.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    actb, aldh2, exchange,
    *expression_birth.parts,
    life_ddx23.retire(0.1 / T, source="Synthetic slow loss balancing delivery initially."),
)
# At unit ATP the initial enzyme amount gives a 1 T mean release delay.
# All capacities and rates are illustrative, on the l04_u46 turnover scale.
start: dict[Stock, Quantity] = {held: 0 * U, enzyme: 0.5 * U}
start.update(expression_birth.start)
parts = (*parts, *life_ddx23.acquisition)
start.update(life_ddx23.start)
