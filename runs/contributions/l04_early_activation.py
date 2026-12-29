"""Resolve the first factor exchange after pre-B recruitment.

R03 CPX-26441 Description (ECO:0000353) places pre-B-act before B-act-I
and before catalytic priming. Human in-vitro cryo-EM structures on a
synthetic substrate (doi:10.1038/s41467-024-50785-0) show KIN17 departing
and CWC22 arriving in this transition. Use them as stage markers. The
concerted exchange, one marker per stage, and obligatory order in this
tracked route are assumptions. Other factors and later activation stages
are lumped. No ATPase step or splicing product is inferred here.

The tri-particle cycle now releases U4 before U5 and U6 recovery.
Use the SF3B1-marked subset of that throughput to drive marker occupancy,
leaving particle and transcript accounting with their existing owners.
Count only the KIN17-positive route. Closed marker cohorts start
available over the short observation window. Choose synthetic rates on
the scale of one exchange per T at unit availability, without a conversion
to physical time or abundance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, function, parameter, reads_amount, spend,
)
from runs.contributions import l04_u46 as particles
from runs.contributions.l04_cdk11a import marked
from runs.nuclear_inventory import cell, nucleus


@function(units_of="precursor")
def capturable(precursor: Quantity, available: Quantity, half: Quantity) -> Quantity:
    return precursor * available / (available + half) if available.value else 0 * U


# doi:10.1038/s44318-024-00052-1, human B complexes. BUD31 and
# RBM22 stabilize U6 at PRP8. Follow the BUD31-positive subset with
# RBM22 permissive. Assume one BUD31 reserved per marker across the
# exchange. Pool later recycling into marker exit. At fixed marked
# input compare limiting BUD31 for CWC22 occupancy and EIF4A3 capture.
@function(units_of="total")
def unreserved(total: Quantity, occupied: Quantity) -> Quantity:
    return total - occupied if total.value > occupied.value else 0 * U


class EarlyActivation(Component):
    source = "CPX-26441 and PMID 39068178. Track KIN17 capture on the U4-released cohort."
    precursor: Stock = reads_amount(U)
    bud31: Stock = reads_amount(U)
    kin17: Stock = reads_amount(U)
    cwc22: Stock = reads_amount(U)
    pre_act: Stock = reads_amount(U)
    act_i: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(1 / T, nonnegative=True)
    _free = unreserved.of(bud31, pre_act + act_i)
    # Assume half engagement at 0.25 U unassigned protein.
    _stable = _free / (_free + 0.25 * U)
    capture = flow(
        source=kin17, target=pre_act,
        rate=_stable * particles.recovery.recovery * capturable.of(precursor, kin17, half), publish_total=True,
    )
    advance = cycle(
        rate=exchange * pre_act * cwc22,
        per_cycle=[spend(1, pre_act), spend(1, cwc22), form(1, kin17), form(1, act_i)],
        publish_extent=True,
    )
    recycle = flow(source=act_i, target=cwc22, rate=return_rate * act_i, publish_total=True)


bud31 = cell.stock(nucleus, "total_bud31", U)
kin17 = cell.stock(nucleus, "kin17_free", U)
cwc22 = cell.stock(nucleus, "cwc22_free", U)
pre_act = cell.stock(nucleus, "kin17_pre_b_act", U)
act_i = cell.stock(nucleus, "cwc22_b_act_i", U)
activation = EarlyActivation(
    precursor=marked, bud31=bud31, kin17=kin17, cwc22=cwc22, pre_act=pre_act, act_i=act_i,
)
parts: tuple[Component, ...] = (activation,)
start: dict[Stock, Quantity] = {bud31: 1 * U, kin17: 1 * U, cwc22: 1 * U, pre_act: 0 * U, act_i: 0 * U}

