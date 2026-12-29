"""O15427 RHEA:29415. Optional glycolytic-cell MCT4 message pulse.

PMID 23935841 reports lactate Km 3.4 and 37.6 mM at pH 5.5 and 7.5.
PMID 31719150 reports lower values by direct metabolite sensing and
discusses pH confounding. Borrow just the latter transport model's
1.7:4.2 mM lactate:pyruvate apparent uptake midpoint ratio as a relative
occupancy proxy. Assume symmetric sides with MCT1 proton and volume
conventions. No calibrated pH. Surface delivery assumes basigin available.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions import translation as tr
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_mct1 import h_in, h_out, outside
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l11_smct1 import outside as bath_pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MonocarboxylateExchange(Component):
    source = (
        "Assume mutually exclusive protonated carrier states with "
        "common 2/T translocation like MCT1. Share cytosolic proton "
        "and external pyruvate above 3/T as for cytosolic lactate. "
        "HCAR1 sees bath lactate and SMCT1 can recover exported pyruvate."
    )
    active: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    relative = parameter(1.7 / 4.2, nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    proton_access = share(hi, capacity=limit * hi, grant=proportional)
    carbon_access = share(po, capacity=limit * po, grant=proportional)
    _den = 1 * U * U + hi * (1 * U + li + relative * pi) + ho * (1 * U + lo + relative * po)
    _common = turnover * active / _den
    lactate_out = cycle(rate=_common * hi * li, per_cycle=[move(1, hi, ho), move(1, li, lo)],
                        publish_extent=True)
    lactate_in = cycle(rate=_common * ho * lo, per_cycle=[move(1, ho, hi), move(1, lo, li)],
                       publish_extent=True)
    pyruvate_out = cycle(rate=_common * relative * hi * pi,
                         per_cycle=[move(1, hi, ho), move(1, pi, po)], publish_extent=True)
    pyruvate_in = cycle(rate=_common * relative * ho * po,
                        per_cycle=[move(1, ho, hi), move(1, po, pi)], publish_extent=True)


message = cell.stock(cytosol, "slc16a3_mrna", U)
engaged = cell.stock(cytosol, "slc16a3_ribosomes", U)
active = cell.stock(cytosol, "surface_mct4_basigin", U)
transport = MonocarboxylateExchange(active=active, li=lactate, lo=outside, pi=pyruvate,
                                    po=bath_pyruvate, hi=h_in, ho=h_out)
delivery = tr.Translation(message=message, free=tr.free, engaged=engaged,
                          product=active).named("translate_slc16a3")
parts: tuple[Component, ...] = (
    transport, delivery,
    degradation(active, 0.1 / T, source="Borrow MCT1 surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, active: 0 * U}
