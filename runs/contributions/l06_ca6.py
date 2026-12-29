"""Contrast secreted CA6 pulses at equal surface CA4 and CA14.
Follow bicarbonate uptake by NBCn1. Sum both bath carbon pools
and net uptake to account for each input carbon.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l11_ca4 import gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleHydration(Component):
    source = (
        "P23280 RHEA:10748, PMID 17228881 recombinant human CA VI "
        "at pH 7.5 and 20 C. 340000/s divided by 49000000/M/s gives "
        "6.9 mM CO2 Km. Borrow CA4 bath 1 mM/U, dilute activity and "
        "buffered 20:1 equilibrium. Assume equal occupancy after "
        "equilibrium scaling, no correction to native secreted form."
    )
    enzyme: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    km = parameter(6.9 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    _available = activity * enzyme * km / (km + carbon + base / 20)
    hydrate = flow(source=carbon, target=base, rate=_available * carbon, publish_total=True)
    dehydrate = flow(source=base, target=carbon, rate=_available * base / 20, publish_total=True)


active = cell.stock(cytosol, "secreted_ca6_outside", U)
parts: tuple[Component, ...] = (
    SolubleHydration(enzyme=active, carbon=gas, base=outside),
    synthesis(active, 0 * U / T, source="Optional soluble holoenzyme entering the bath."),
    degradation(active, 0.1 / T, source="Assume bath clearance on CA4 residence scale."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
