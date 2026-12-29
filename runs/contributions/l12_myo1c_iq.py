"""O00159. PMC7086031, purified motor fragments. CaM dissociation
favours 14-3-3 beta binding without requiring phosphorylation.
Assume one exchangeable IQ light chain per motor and one binding
unit of YWHAB (a dimer) per exposed motor. Retain other light chains.
Assume only CaM-complete motor enters l11_myo1c delivery. This
availability approximation does not imply direct RalA competition
or inhibition of ATPase by YWHAB. Restrict exchange to free motors.

At fixed motor pulse vary calcium and compare RalA delivery and
BRF1-accessible YWHAB. Count vacant and held toward total motor,
held toward YWHAB and local released CaM plus occupied light chains
toward CaM, allowing loss of assembled motor through existing turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l11_myo1c import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LightChainExchange(Component):
    source = __doc__
    full: Stock = reads_amount(U)
    open_iq: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    # Borrow l03_mylk rapid calcium gate at 1 U and l11_myo1c
    # encounter and dissociation scales. No persistent Ca capture.
    limit = parameter(2 / T, nonnegative=True)
    # l12_nphs1 shares free assembled MYO1C among cargo and IQ routes.
    vacant_sites = share(open_iq, capacity=limit * open_iq, grant=proportional)
    off = parameter(1 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    detach = cycle(rate=off * full * ca / (ca + 1 * U),
                   per_cycle=[move(1, full, open_iq), form(1, light)])
    restore = cycle(rate=bind * open_iq * light,
                    per_cycle=[move(1, open_iq, full), spend(1, light)])


light = cell.stock(cytosol, "myo1c_released_calm1", U)
vacant = cell.stock(cytosol, "myo1c_open_iq", U)
held = cell.stock(cytosol, "myo1c_iq_ywhab", U)
parts: tuple[Component, ...] = (
    LightChainExchange(full=motor, open_iq=vacant, light=light, ca=calcium),
    # Borrow BRF1 kinetics, 1/T at unit YWHAB and 2 T mean residence.
    AdaptorProtection(available=ywhab, substrate=vacant, protected=held).named("myo1c_ywhab"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (light, vacant, held)}
