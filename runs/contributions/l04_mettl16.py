"""Place the existing incoming U6 pulse before its first modification.

R03 Q86W50 GO:0120048 IDA 518894–6 and RHEA:52808. Human METTL16
association with early U6 factors and A43 methylation (PMID 29051200)
motivate an early window. Assume that window closes at first transfer
or on unmodified release, before the THUMPD2 step. This order and
equivalent later access for both classes are modeling choices. Later
particle function is unresolved. Count methylated arrivals by transfer
extent, not by measuring the pooled recipient.

At 4 U shared SAM and 1 U active enzyme assume 1/T methylation per
precursor, matching THUMPD2 for comparison. Set competing unmodified
exit at 1/T. Preserve the 0.1 U pulse across modules, without adding a
second source. One donor consumed per mark, protons implicit.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions import l04_thumpd2 as later, l07_kmt2a as donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EarlyU6(Component):
    source = "Q86W50. Share a 2/T early U6 processing capacity between both routes."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    outgoing: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * substrate * sam,
        per_cycle=[spend(1, substrate), spend(1, sam), form(1, outgoing), form(1, sah)],
        publish_extent=True,
    )
    bypass = flow(source=substrate, target=outgoing, rate=escape * substrate, publish_total=True)


active = cell.stock(nucleus, "active_mettl16", U)
early = cell.stock(nucleus, "early_u6", U)
processing = EarlyU6(
    enzyme=active, substrate=early, outgoing=later.incoming, sam=donor.sam, sah=donor.sah,
)
parts: tuple[Component, ...] = (
    processing,
    synthesis(active, 0.1 * U / T, source="Assume steady nuclear METTL16 delivery."),
    degradation(active, 0.1 / T, source="Assumed mean 10 T interval, matching THUMPD2 renewal."),
)
start: dict[Stock, Quantity] = {active: 1 * U, early: 0.1 * U}


# METTL16 (UniProt Q86W50, RHEA:52808) supplies the nucleus pool read by EarlyU6.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "METTL16", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
