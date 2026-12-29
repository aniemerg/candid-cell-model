"""VGAT shares vesicle proton recovery between GAD and GlyT2 cargo.

Compare GABA content and V-ATPase demand at fixed GAD2 and varied
GlyT2 input in a mixed inhibitory terminal. Count each transmitter
across cytosol and vesicles and one displaced proton per event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l08_taut import inside
from runs.contributions.l08_vglut1 import vesicle, acid, displaced
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class InhibitoryLoading(Component):
    source = (
        "Q9H598 RHEA:70979. PMID 32714574 summarizes GABA vs glycine "
        "IC50 about 5 vs 25 mM. Use only the fivefold preference as "
        "a competitive weight, assume GABA midpoint 1 U. Hnasko and "
        "Edwards 2012 Neurotransmitter Corelease discuss uncertain H+ "
        "coupling. Assume one effective proton as for VGLUT1 and "
        "permissive chloride and voltage. Match VGLUT1 at unit GABA "
        "alone with unit transporter and available acid."
    )
    transporter: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    loaded_gaba: Stock = reads_amount(U)
    loaded_gly: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    weight = parameter(0.2, nonnegative=True)
    _rate = activity * transporter * lumen / (half + gaba + weight * gly)
    load_gaba = cycle(rate=_rate * gaba, per_cycle=[move(1, gaba, loaded_gaba), move(1, lumen, returned)],
                      publish_extent=True)
    load_gly = cycle(rate=_rate * weight * gly, per_cycle=[move(1, gly, loaded_gly), move(1, lumen, returned)],
                     publish_extent=True)


active = cell.stock(vesicle, "active_vgat", U)
loaded_gaba = cell.stock(vesicle, "gaba", U)
loaded_gly = cell.stock(vesicle, "glycine", U)
parts: tuple[Component, ...] = (
    InhibitoryLoading(transporter=active, gaba=inside, gly=glycine, loaded_gaba=loaded_gaba,
                      loaded_gly=loaded_gly, lumen=acid, returned=displaced),
    synthesis(active, 0 * U / T, source="Optional inhibitory terminal pulse."),
    degradation(active, 0.1 / T, source="Borrow VGLUT1 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, loaded_gaba: 0 * U, loaded_gly: 0 * U}
