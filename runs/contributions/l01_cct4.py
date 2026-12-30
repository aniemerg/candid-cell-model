"""P50991. Compare tubulin folding and CCT5 sequestration at fixed
late partners with variable CCT4 delivery. Supply separate chains in
place of the matched CCT2/4/7 input. Each core contributes one CCT4 to
the existing ring pathway, one per eventual client slot.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l01_cct5 import five, core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EarlyPair(Component):
    source = (
        "PMID 37625406 human TRiC subcomplexes support contiguous "
        "7-5-2-4 assembly. Approximate two adjacent pairs forming before "
        "joining, with 1 T association at unit input as for CCT5 and "
        "4 T pair residence. Assume ADP-loaded chains. PMID 23612981 "
        "motivates assigning ATPase activity to the mature chaperonin. "
        "Keep ATP use on folding steps, no free-chain hydrolysis."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=ceiling * pair, grant=proportional)
    bind = cycle(rate=capture * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, pair)])
    split = cycle(rate=release * pair,
                  per_cycle=[spend(1, pair), form(1, first), form(1, second)])


class HemisphereAssembly(Component):
    source = "Borrow CCT5 capture and free subunit allocation. Retain assembled cores."
    four: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(four, capacity=ceiling * four, grant=proportional)
    join = cycle(rate=capture * left * right,
                 per_cycle=[spend(1, left), spend(1, right), form(1, core)], publish_extent=True)


two, four, seven, left, right = (
    cell.stock(cytosol, name, U) for name in (
        "available_cct2", "available_cct4", "available_cct7", "cct7_cct5", "cct2_cct4",
    )
)
parts: tuple[Component, ...] = (
    EarlyPair(first=seven, second=five, pair=left).named("cct7_cct5_capture"),
    EarlyPair(first=two, second=four, pair=right).named("cct2_cct4_capture"),
    HemisphereAssembly(four=four, left=left, right=right, core=core),
    synthesis(four, 0 * U / T, source="Optional supply of assembly-ready CCT4."),
    degradation(four, 0.05 / T, source="Borrow free CCT5 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (two, four, seven, left, right)}


# CCT4 (UniProt P50991, RHEA:13065) supplies the cytosol pool read by EarlyPair.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_cct4 = measured_lifetime("CCT4", four)
parts = life_cct4.renew(parts)
start.update(life_cct4.start)
expression_birth = expression_sources.replace_supply(
    parts, "CCT4", life_cct4.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
