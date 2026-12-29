"""A defined peptidyl-tRNA-Ala pulse competes for the existing RQC slots.

R-HSA-9948362 specifies three charged UBE2D1 inputs and three discharged
outputs. PMID 40169231 supports TCF25-imposed K48 selectivity in vitro.
Treat the shared cytosolic UBE2D capacity as UBE2D1-compatible. Count
one precharged package per Ub as in l08_pex5l_tag. The tag travels with
the chain through ANKZF1 and downstream clearance, without Ub recovery.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_rqc import available
from runs.contributions.l08_pex5l_tag import PeroxisomalUbiquitination, e2
from runs.contributions.l09_ankzf1 import cargo
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ltn1Recruitment(Component):
    source = (
        "Assume one existing RQC slot includes NEMF, LTN1 and TCF25. "
        "Borrow l06_rqc encounter scale and closed capacity. Each "
        "occupied slot is the active E3 complex until extraction. "
        "Return via l09_ankzf1 only. No separate LTN1 synthesis."
    )
    available: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    binding = parameter(3 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * available * chain,
                    per_cycle=[spend(1, available), spend(1, chain), form(1, ligase)])


class Ltn1Transfer(PeroxisomalUbiquitination):
    source = (
        "Each active RQC assembly holds one E2 at a time. Borrow the "
        "PEX5L encounter and 1/T transfer for initiation and extension. "
        "Treat three transfers as sufficient for this VCP input only."
    )


class AcceptorOrientation(Component):
    source = (
        "Q9BQ70, PMID 40169231. TCF25 in the reserved assembly "
        "orients the acceptor ubiquitin during extension only. "
        "Use a reversible pre-equilibrium surrogate before E2 "
        "capture, 1 T for positioning and 2 T residence. In this "
        "K48-selective branch only positioned chains extend. No "
        "second TCF25 molecule or additional ubiquitin consumed."
    )
    loose: Stock = reads_amount(U)
    aligned: Stock = reads_amount(U)
    position = parameter(1 / T, nonnegative=True)
    relax = parameter(0.5 / T, nonnegative=True)
    orient = flow(source=loose, target=aligned, rate=position * loose, publish_total=True)
    escape = flow(source=aligned, target=loose, rate=relax * aligned)


chain = cell.stock(cytosol, "unbound_60s_peptidyl_trna_ala", U)
stages = tuple(cell.stock(cytosol, f"ltn1_ala_ub_{i}", U) for i in range(3))
bound = tuple(cell.stock(cytosol, f"ltn1_ala_ub_{i}_with_ube2d_ub", U) for i in range(3))
assembly = Ltn1Recruitment(available=available, chain=chain, ligase=stages[0])
aligned = tuple(cell.stock(cytosol, f"tcf25_aligned_ltn1_ala_ub_{i}", U) for i in (1, 2))
inputs = (stages[0], *aligned)
orientations = tuple(
    AcceptorOrientation(loose=stages[i], aligned=site).named(f"orient_acceptor_{i}")
    for i, site in enumerate(aligned, 1)
)
steps = tuple(
    Ltn1Transfer(occupied=inputs[i], e2=e2, package=donor, complexed=bound[i],
                 tagged=product).named(f"ltn1_transfer_{i + 1}")
    for i, product in enumerate((*stages[1:], cargo))
)
parts: tuple[Component, ...] = (
    assembly, Access(pool=available).named("ltn1_slot_access"), *orientations, *steps,
    *(Access(pool=s).named(f"tcf25_positioned_access_{i}") for i, s in enumerate(aligned, 1)),
)
# Compare cargo arrival at fixed E2 while varying positioning. Aligned
# states hold the same partners and Ub counts as their loose counterparts.
# Supply chain with reserved 40S. Include all stages and bound states
# in ribosome, tRNA and RQC totals. Each bound state also holds one E2.
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (chain, *stages, *aligned, *bound)}
