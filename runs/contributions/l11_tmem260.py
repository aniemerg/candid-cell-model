"""Q9NX78 RHEA:17377, PMID 37186866. Cellular TMEM260 deficiency
partly impaired plexin B2 maturation. Select a sensitive subcohort
with one final unoccupied IPT domain site. Exclude other receptors
that can mature without the mark. Use the PIGB donor, carrier return
and unit illustrative transfer scale. Buffer protons.

At matched precursor pulses compare PIGB Man3 and ALG9 extents as
TMEM260 supply changes. Include one mannose per modified receptor
in either location, returning one Dol-P per new mannose.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlexinMaturation(Component):
    source = (
        "PMID 37186866. Assume downstream processing and passage through "
        "Golgi in 2 T on average as for the CD36 illustration. Stop at "
        "delivery, retaining the glycan on the mature receptor."
    )
    modified: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=modified, target=mature, rate=transit * modified, publish_total=True)


active, precursor, modified, surface = (
    cell.stock(cytosol, label, U) for label in
    ("er_active_tmem260", "er_plxnb2_precursor", "er_plxnb2_o_man", "surface_plxnb2")
)
parts: tuple[Component, ...] = (
    MannoseTransfer(active=active, donor=donor, carrier=dol_p, target_site=precursor,
                    product=modified).named("tmem260_plxnb2"),
    PlexinMaturation(modified=modified, mature=surface),
    synthesis(active, 0.1 * U / T, source="Assume maintenance at 1 U."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime, five mean transit intervals."),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, modified: 0 * U, surface: 0 * U}
