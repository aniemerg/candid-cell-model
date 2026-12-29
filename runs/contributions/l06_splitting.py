"""Follow an explicitly diverted ribosome set until the 60S chain is accessible."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Splitting(Component):
    source = (
        "R03 CPX-2656 Description (ECO:0005547, inferred) places ZNF598 "
        "recognition and ribosome ubiquitination before RQT (CPX-6642) "
        "dissociation and NEMF binding. Reactome 99 R-HSA-9948291, PMID "
        "36302773: ASCC2 recognizes ribosomal K63-linked ubiquitin. Count "
        "intact ASCC2:ASCC3:TRIP4 particles. Assume the required marks on "
        "this explicitly stalled cohort, distinct from chain tagging. "
        "Rapid binding approximation E*S/(K+E+S) bounds occupancy by both "
        "totals, underestimating tight binding near equivalence. Tagged "
        "includes transient complexes. Assume K=1 U and scale dissociation "
        "by two to retain 3/T dilute turnover at 1 U RQT. Ubiquitin and "
        "energy buffered. Reserve the matching 40S until 60S reuse. "
        "Marks can also be erased and unmarked stalls read through in "
        "l09_otud1_rps10, so exits share a 10/T limit, above any single rate."
    )
    stalled: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    recognition = parameter(3 / T, nonnegative=True)
    dissociation = parameter(3 / T, nonnegative=True)
    ceiling = parameter(10 / T, nonnegative=True)
    unmarked_exits = share(stalled, capacity=ceiling * stalled, grant=proportional)
    marked_exits = share(tagged, capacity=ceiling * tagged, grant=proportional)
    mark = flow(source=stalled, target=tagged, rate=recognition * stalled, publish_total=True)
    _bound = machinery * tagged / (1 * U + machinery + tagged)
    split = flow(source=tagged, target=accessible, rate=2 * dissociation * _bound, publish_total=True)


stalled = cell.stock(cytosol, "stalled_80s", U)
tagged = cell.stock(cytosol, "tagged_stalled_80s", U)
waiting = cell.stock(cytosol, "stalled_60s_chains", U)
active = cell.stock(cytosol, "active_ascc2_ascc3_trip4", U)
rqt = Splitting(stalled=stalled, tagged=tagged, accessible=waiting, machinery=active)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced supply of intact RQT at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T mean lifetime across transient states.")
parts: tuple[Component, ...] = (rqt, supply, loss)
# No existing stalled cohort in the illustrative initial condition.
start: dict[Stock, Quantity] = {active: 1 * U, stalled: 0 * U, tagged: 0 * U, waiting: 0 * U}
