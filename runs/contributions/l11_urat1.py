"""Short uptake pulse in a compatible renal epithelial cell.

Interpret the common bath as the apical side for this pulse. Compare
orotate entry and extracellular lactate at fixed starting lactate with
and without urate. Each incoming anion exchanges for one lactate. Include
CAD pathway fluxes in the orotate balance and LDH and MCTs for lactate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_cad import orotate
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_mct1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ApicalExchange(Component):
    source = (
        "Q96S37 RHEA:72003. PMID 12024214 human renal urate exchanger "
        "Km 371 micromolar. PMID 21350910 HEK-hURAT1 orotate uptake "
        "Km 5.2 micromolar with inhibition by urate. Assume common apical "
        "volume at 100 micromolar per U giving 3.71 and 0.052 U, shared "
        "binding site, lactate counterion also for orotate, and equal "
        "1/T limiting rates at 1 U lactate. Neglect reversal during "
        "initial inward drive. Include two lactate demands under one "
        "access budget shared with the existing metabolic sinks."
    )
    enzyme: Stock = reads_amount(U)
    urate_o: Stock = reads_amount(U)
    urate_i: Stock = reads_amount(U)
    orotate_o: Stock = reads_amount(U)
    orotate_i: Stock = reads_amount(U)
    lactate_i: Stock = reads_amount(U)
    lactate_o: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    _u = urate_o / (3.71 * U)
    _o = orotate_o / (0.052 * U)
    _rate = turnover * enzyme * lactate_i / (1 + _u + _o)
    reclaim = cycle(rate=_rate * _u,
                    per_cycle=[move(1, urate_o, urate_i), move(1, lactate_i, lactate_o)],
                    publish_extent=True)
    recover = cycle(rate=_rate * _o,
                    per_cycle=[move(1, orotate_o, orotate_i), move(1, lactate_i, lactate_o)],
                    publish_extent=True)


carrier = cell.stock(cytosol, "apical_urat1", U)
urate_o = cell.stock(cytosol, "urate_outside", U)
urate = cell.stock(cytosol, "urate", U)
orotate_o = cell.stock(cytosol, "orotate_outside", U)
route = ApicalExchange(enzyme=carrier, urate_o=urate_o, urate_i=urate,
                       orotate_o=orotate_o, orotate_i=orotate, lactate_i=lactate, lactate_o=outside)
supply = synthesis(carrier, 0 * U / T, source="Conditional apical pulse without replacement.")
loss = degradation(carrier, 0.05 / T, source="Assume mean 20 T surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U, urate_o: 0 * U, urate: 0 * U, orotate_o: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l11_urat1_carrier_access"),
)
