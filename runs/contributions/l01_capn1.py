"""Two calcium-response windows feed a single talin head/rod inventory.

P07384, PMID 34570183 describes talin cleavage in human platelets
and distinct calcium sensitivities of mu- and m-calpain. Model the
head/rod event on free talin only. Assume this cut is accessible to
both isoforms. Borrow only the ordering of calcium sensitivity, with
no concentration calibration or transfer of platelet proportions.

Compare intact beta1 engagement and talin-head occupancy at matched
total initial calpain across isoform proportions. Count resting and
active CAPN1:CAPNS1 pairs separately from CAPN2. Count cleavage once
via rods or all head states, never by adding fragment counts together.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_calpain import CalciumGate, TalinCleavage, talin, calcium, head, rod
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuGate(CalciumGate):
    source = (
        "Borrow the CAPN2 squared response with buffered Ca. Assume "
        "half-activation at 0.5 U instead of 1 U using fourfold "
        "activation coefficient and unchanged 1/T relaxation."
    )


class MuCut(TalinCleavage):
    source = (
        "Assume equal 1/(U T) effective activity on unbound talin "
        "and the same two fragments as the CAPN2 head/rod reaction."
    )


resting = cell.stock(cytosol, "resting_capn1_capns1", U)
active = cell.stock(cytosol, "active_capn1_capns1", U)
parts: tuple[Component, ...] = (
    MuGate(available=calcium, inactive=resting, active=active, activation=4 / (U * U * T)),
    MuCut(enzyme=active, intact=talin, head=head, rod=rod),
    Access(pool=resting).named("mu_calpain_access"),
    synthesis(resting, 0 * U / T, source="Optional finite heterodimer input."),
    degradation(resting, 0.1 / T, source="Borrow CAPN2 idle lifetime without mapping liver hours."),
)
start: dict[Stock, Quantity] = {resting: 0 * U, active: 0 * U}
