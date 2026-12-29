"""At matched GTP and active cyclase compare rod PDE6 substrate
and CNGB1 calcium influx across GCAP2 and GCAP1 pulses. Keep the
existing GCAP1 calcium binding and RetGC1 arm. Count one exchangeable
Ca per inhibited sensor and one PPi per cyclic GMP. Rapid nucleotide
and calcium exchange with bulk as for the rod channel.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_gcap1 import calcium, sensor, gtp, cgmp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetGcTwo(Component):
    source = (
        "P51841 RHEA:13665 PMID 7777544. PMID 21598940 mouse retinal "
        "cyclases with GCAP1 vs GCAP2 show Ca inhibition midpoints "
        "132-139 vs 50-59 nM. Use approximate ratio 0.4 as effective "
        "GCAP2 midpoint relative to GCAP1 at 1 U, buffered Mg. Assume "
        "equal activator competition at 1 U and 2/T per active site "
        "to match existing RetGC1 rate at unit sensor and GTP. Limit "
        "to sensor-stimulated production. No basal component."
    )
    enzyme: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    inhibit = cycle(rate=binding * calcium * two,
                    per_cycle=[move(1, two, inhibited), spend(1, calcium)])
    restore = cycle(rate=release * inhibited,
                    per_cycle=[move(1, inhibited, two), form(1, calcium)])
    _stimulated = (one + two) / (1 * U + one + two)
    produce = cycle(rate=activity * enzyme * _stimulated * donor,
                    per_cycle=[move(1, donor, product), form(1, ppi)], publish_extent=True)


enzyme = cell.stock(cytosol, "membrane_retgc2_sites", U)
two = cell.stock(cytosol, "activating_gcap2", U)
inhibited = cell.stock(cytosol, "ca_gcap2", U)
parts: tuple[Component, ...] = (
    RetGcTwo(enzyme=enzyme, one=sensor, two=two, inhibited=inhibited,
             calcium=calcium, donor=gtp, product=cgmp, ppi=ppi),
    synthesis(enzyme, 0 * U / T, source="Optional mature RetGC2 dimer input in site equivalents."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T RetGC1 residence."),
)
# Closed GCAP2 pulse as for GCAP1.
start: dict[Stock, Quantity] = {enzyme: 0 * U, two: 0 * U, inhibited: 0 * U}
