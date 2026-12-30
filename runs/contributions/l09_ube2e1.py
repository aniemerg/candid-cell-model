"""P51965, PMID 28073915. UBE2E1 associates with RING1A/B and
supports H2AK119 monoubiquitination. Test availability to the RNF2
and RYBP form of PRC1.6 specifically as a hypothesis. Sequester the
writer from its buffered-donor reaction while engaged with UBE2E1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_rnf2 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2a import RAD6Charging, e1, ubiquitin, atp_c, amp, ppi
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class Ube2e1Loading(RAD6Charging):
    source = "Assume the 1 T nuclear RAD6A UBA1 loading delay at unit partners."


class WriterEngagement(Component):
    source = (
        "Borrow 1 T unit-input association and 2 T residence as for "
        "other nuclear E2 encounters. Match the buffered l07_pcgf6 "
        "0.15/(U T) write rate. Each event returns the intact RNF2 "
        "complex and one discharged UBE2E1. Existing PR-DUB erases "
        "the mark. Include occupied enzyme in PRC1 and E2 totals."
    )
    writer: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.15 / (U * T), nonnegative=True)
    bind = cycle(rate=association * writer * charged,
                 per_cycle=[spend(1, writer), spend(1, charged), form(1, occupied)])
    escape = cycle(rate=off * occupied,
                   per_cycle=[spend(1, occupied), form(1, writer), form(1, charged)])
    write = cycle(rate=transfer * occupied * substrate,
                  per_cycle=[move(1, substrate, marked), spend(1, occupied), form(1, writer), form(1, idle)])


idle = cell.stock(nucleus, "free_ube2e1", U)
charged = cell.stock(nucleus, "charged_ube2e1", U)
bound = cell.stock(nucleus, "prc16_ring2_rybp_ube2e1_ub", U)
# UBE2E1 (UniProt P51965, GO:0004842) supplies the nucleus pool read by Ube2e1Loading.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "UBE2E1", idle, 0.025 * U / T,
    source='Match effective nuclear UBE2D1 supply.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    Ube2e1Loading(e1=e1, free=idle, ub=ubiquitin, atp=atp_c, charged=charged, amp=amp, ppi=ppi),
    WriterEngagement(writer=active, charged=charged, occupied=bound, idle=idle, substrate=h2a, marked=h2aub),
    Access(pool=idle).named("ube2e1_access"),
    # TOPORS in l09_topors_p53 draws on the charged enzyme beside the writer here.
    Access(pool=charged).named("charged_ube2e1_access"),
    Access(pool=bound).named("ube2e1_writer_access"),
    *expression_birth.parts,
    degradation(idle, 0.1 / T, source="Borrow nuclear UBE2D1 idle lifetime."),
)
start: dict[Stock, Quantity] = {idle: 0.25 * U, charged: 0 * U, bound: 0 * U}
start.update(expression_birth.start)
