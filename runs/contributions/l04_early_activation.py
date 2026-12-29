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
from runs.contributions.l09_turnover import Access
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
    # PMID 32329775, human CWC27/CWC22 heterodimer compatible
    # with B-act and EIF4A3. Resolve the heterodimer-positive route.
    # Assume preassembly and release of CWC27 on marker recycling
    # before C-complex EJC formation. Count pair and act_i in both
    # totals. At matched CWC22 vary CWC27 for KIN17 sequestration
    # and downstream PRP2 demand. Assume twice the exchange rate at
    # unit proteins and 2 T residence for the isolated dimer.
    cwc27: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * cwc27 * cwc22,
                 per_cycle=[spend(1, cwc27), spend(1, cwc22), form(1, pair)])
    leave = cycle(rate=dissociation * pair,
                  per_cycle=[spend(1, pair), form(1, cwc22), form(1, cwc27)])
    advance = cycle(
        rate=exchange * pre_act * pair,
        per_cycle=[spend(1, pre_act), spend(1, pair), form(1, kin17), form(1, act_i)],
        publish_extent=True,
    )
    recycle = cycle(rate=return_rate * act_i,
                    per_cycle=[spend(1, act_i), form(1, cwc22), form(1, cwc27)], publish_extent=True)


bud31 = cell.stock(nucleus, "total_bud31", U)
kin17 = cell.stock(nucleus, "kin17_free", U)
cwc22 = cell.stock(nucleus, "cwc22_free", U)
pre_act = cell.stock(nucleus, "kin17_pre_b_act", U)
act_i = cell.stock(nucleus, "cwc22_b_act_i", U)
cwc27 = cell.stock(nucleus, "free_cwc27", U)
pair = cell.stock(nucleus, "cwc22_cwc27", U)
activation = EarlyActivation(cwc27=cwc27, pair=pair,
    precursor=marked, bud31=bud31, kin17=kin17, cwc22=cwc22, pre_act=pre_act, act_i=act_i,
)
parts: tuple[Component, ...] = (activation, Access(pool=pair).named("cwc22_cwc27_access"))
start: dict[Stock, Quantity] = {bud31: 1 * U, kin17: 1 * U, cwc22: 1 * U, pre_act: 0 * U, act_i: 0 * U}


start.update({cwc27: 1 * U, pair: 0 * U})
