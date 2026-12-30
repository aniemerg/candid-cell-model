"""Q5I0X4. PMID 40739340 Fig 4, human PEX39 stabilizes the
weak PEX7-PHYH interaction in binding assays. Resolve this cargo
only. Assume capture of the transient binary complex and release
of PEX39 when PEX5L takes over, before PEX13 docking. The order
is an effective approximation. No catalytic gain after delivery.

At equal limiting PEX5L and matrix sites vary PEX39. Compare
PHYH maturation, phytanoyl-CoA use and ACAA1 delivery. One
stabilized complex retains one each of PEX39, PEX7 and pro-PHYH.
Only the free PEX7-PHYH binary undergoes rapid cargo escape.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l06_phyh import loaded, competent
from runs.contributions.l08_pts2 import pex5l
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PexProtection(Component):
    source = (
        "Use PEX5L encounter 1/(U T) for both steps. Assume PEX39 "
        "dwell 2 T without handoff versus 0.5 T unprotected cargo "
        "lifetime. No compartment or hours conversion."
    )
    protector: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    protect = cycle(rate=k * binary * protector,
                    per_cycle=[move(1, binary, stable), spend(1, protector)])
    release = cycle(rate=off * stable, per_cycle=[move(1, stable, binary), form(1, protector)])
    handoff = cycle(rate=k * stable * long,
                    per_cycle=[move(1, stable, cargo), spend(1, long), form(1, protector)],
                    publish_extent=True)


free = cell.stock(cytosol, "available_pex39", U)
held = cell.stock(cytosol, "pex39_pex7_phyh", U)
parts: tuple[Component, ...] = (
    PexProtection(protector=free, binary=loaded, stable=held, long=pex5l, cargo=competent),
    Access(pool=free).named("pex39_access"),
    Access(pool=held).named("pex39_phyh_access"),
    synthesis(free, 0 * U / T, source="Optional PEX39 pulse."),
    degradation(free, 0.1 / T, source="Assume five free binding intervals per lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}


# PEX39 (UniProt Q5I0X4, GO:0005053) supplies the cytosol pool read by PexProtection.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PEX39", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
