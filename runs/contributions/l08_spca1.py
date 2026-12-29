"""Human-GEM MAR20214 P98194. Compare CANT1 donor recycling
and NCKX5 at fixed SPCA2 with different free cofilin after LIMK1
activation. Count one ATP hydrolysis per Ca or Mn delivered. The
sum of cytosolic and Golgi amounts is unchanged for each ion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_atp2c2 import calcium, ca, mn, stored, atp_c, adp_c, phosphate_c
from runs.contributions.l12_limk1 import cofilin, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActinSensitivePump(Component):
    source = (
        "PMID 25179631 cofilin recruitment of F-actin stimulates "
        "TGN calcium uptake via SPCA1. Assume rapid access to small "
        "fractions of each bulk pool, 1 U half levels, and stimulation "
        "from 20% basal to full activity. Borrow SPCA2 0.03 and 0.06 "
        "micromolar scales at 100 micromolar/U and 0.1/T saturated "
        "turnover at unit ATP. Assume shared regulation of Mn pumping "
        "and buffered water and protons."
    )
    pump: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    manganese: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    basal = parameter(0.2, within=(0, 1))
    _gate = free / (1 * U + free) * polymer / (1 * U + polymer)
    _active = pump * (basal + (1 - basal) * _gate)
    _ca = cyt / (0.0003 * U)
    _mn = manganese / (0.0006 * U)
    _rate = activity * _active * atp / (1 + _ca + _mn)
    fill = cycle(rate=_rate * _ca, per_cycle=[move(1, cyt, golgi), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)
    load = cycle(rate=_rate * _mn, per_cycle=[move(1, manganese, store), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)


active = cell.stock(cytosol, "golgi_active_spca1", U)
parts: tuple[Component, ...] = (
    ActinSensitivePump(pump=active, free=cofilin, polymer=filament, cyt=calcium, golgi=ca,
                       manganese=mn, store=stored, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0.1 * U / T, source="Assume Golgi insertion balances one U."),
    degradation(active, 0.1 / T, source="Borrow SPCA2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
