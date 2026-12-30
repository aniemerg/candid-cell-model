"""Resolve first BMS1-RCL1 recruitment to an incomplete nucleolar set.

Q14692 RHEA:19669 (GTPase inferred), PMID 34516797 human processome.
PMID 16307926 reports coupling between yeast Bms1, Rcl1, GTP and U3.
Borrow GTP-dependent recruitment. Timing of hydrolysis and one event
per newly completed set are assumptions. The transferred pair remains
in the reusable set like UTP20. Later nucleotide exchange is implicit.

Move 0.25 U from l05_processome.available to incomplete, with 0.25 U
RCL1. Compare BMS1 pulses at equal GTP and pre-rRNA. Follow A1 cleavage
and mature 40S supply. Count incomplete and waiting in total sets and
one BMS1 plus RCL1 per completed set. Loading moves GTP into the pair.
Each handoff releases GDP and phosphate. No separate cleavage assigned.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_processome import pre
from runs.contributions.l07_sl1 import pre_rrna
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RclRecruitment(Component):
    source = (
        "Assume fast nucleocytosolic nucleotide exchange and buffered "
        "water. Borrow UTP20 capture and recruitment scales, 1/T loading "
        "at 0.25 U RCL1 and unit GTP, 2/T free BMS1 access including loss."
    )
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=ceiling * factor, grant=proportional)
    loading = parameter(4 / (U * U * T), nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    recruitment = parameter(4 / (U * T), nonnegative=True)
    load = cycle(rate=loading * factor * partner * donor,
                 per_cycle=[move(1, factor, pair), spend(1, partner), spend(1, donor)])
    capture = cycle(rate=association * precursor * incomplete,
                    per_cycle=[move(1, incomplete, waiting), spend(1, precursor)])
    handoff = cycle(rate=recruitment * waiting * pair,
                    per_cycle=[move(1, waiting, assembled), spend(1, pair), form(1, spent), form(1, pi)],
                    publish_extent=True)


active, rcl1, loaded, incomplete, waiting = (
    cell.stock(nucleus, name, U) for name in (
        "free_bms1", "free_rcl1", "bms1_rcl1_gtp", "ssu_without_bms1_rcl1", "ssu_waiting_bms1_rcl1",
    )
)
route = RclRecruitment(factor=active, partner=rcl1, pair=loaded, donor=gtp, spent=gdp, pi=phosphate_c,
                       precursor=pre_rrna, incomplete=incomplete, waiting=waiting, assembled=pre)
supply = synthesis(active, 0 * U / T, source="Optional nucleolar arrival alongside closed RCL1 pulse.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime before assembly.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, rcl1, loaded, incomplete, waiting)}


# BMS1 (UniProt Q14692, RHEA:19669) supplies the nucleus pool read by RclRecruitment.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_bms1 = measured_lifetime("BMS1", active)
parts = life_bms1.renew(parts)
start.update(life_bms1.start)
expression_birth = expression_sources.replace_supply(
    parts, "BMS1", life_bms1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
