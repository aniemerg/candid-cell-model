"""Q8WXB1 RHEA:54192, PMID 23921388. ATP-associated HSPA8 pulse.

Human METTL21A methylates HSPA8 on lysine. Resolve three donor
transfers, allowing release of incompletely modified molecules.
Use an additional cohort with one ATP already bound per chaperone
and an available Arg469. Entry into the PRMT7 pool ends observation
of the lysine state. Ordering is illustrative. No change to PRMT7
or CMA specificity assumed. Do not methylate mixed free HSPA8 again.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l04_prmt7 import plain
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class Hspa8Lysine(Component):
    source = (
        "Borrow PRMT7 rapid SAM exchange and 1/T per transfer at 4 U "
        "donor and unit enzyme. Assume distributive encounters and "
        "0.25/T exit at each stage. Bound ATP stays with the client."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    onward: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    _rate = activity * enzyme * donor
    first = cycle(rate=_rate * zero, per_cycle=[move(1, zero, one), move(1, donor, spent)])
    second = cycle(rate=_rate * one, per_cycle=[move(1, one, two), move(1, donor, spent)])
    third = cycle(rate=_rate * two, per_cycle=[move(1, two, three), move(1, donor, spent)])
    plain_exit = flow(source=zero, target=onward, rate=release * zero, publish_total=True)
    mono_exit = flow(source=one, target=onward, rate=release * one, publish_total=True)
    di_exit = flow(source=two, target=onward, rate=release * two, publish_total=True)
    tri_exit = flow(source=three, target=onward, rate=release * three, publish_total=True)


enzyme = cell.stock(cytosol, "active_mettl21a", U)
states = tuple(cell.stock(cytosol, f"hspa8_atp_lys_me{i}", U) for i in range(4))
# METTL21A (UniProt Q8WXB1, RHEA:54192) supplies the cytosol pool read by Hspa8Lysine.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "METTL21A", enzyme, 0.1 * U / T,
    source='Assume steady supply at 1 U.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    Hspa8Lysine(enzyme=enzyme, donor=sam, spent=sah, zero=states[0], one=states[1],
                two=states[2], three=states[3], onward=plain),
    *expression_birth.parts,
    degradation(enzyme, 0.1 / T, source="Borrow PRMT7 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, **{s: 0 * U for s in states}}
start.update(expression_birth.start)
