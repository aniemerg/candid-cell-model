"""Q13733 RHEA:18353. Optional human germ-cell surface cohort.
PMID 16861705 reports higher sodium and lower potassium affinity
of human alpha4-beta1 than alpha1-beta1 in a heterologous comparison.
Use preassembled 1:1 alpha4-beta1 without FXYD modulation. No inference
about tissue abundance, membrane potential or cell behavior.

Compare shared alpha1 pump demand at fixed initial ions with or without
alpha4. Each alpha4 turnover returns three cytosolic Na to bath, brings
in two K, and converts ATP to ADP and Pi. The two pump cohorts compete
for the same substrates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_atp1a3 import ions, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaFourPump(Component):
    source = (
        "The alpha1 reference uses linear rates without measured "
        "midpoints. For this comparison choose Na half its 3 U reference "
        "and K twice its 2 U reference as illustrative occupancy scales. "
        "Match alpha3 maximal turnover at unit ATP. Buffer water, Mg "
        "and protons. Assume maintained forward drive."
    )
    enzyme: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    sodium = parameter(1.5 * U, within=(0.001, 1000))
    potassium = parameter(4 * U, within=(0.001, 1000))
    activity = parameter(0.25 / (U * T), nonnegative=True)
    pump = cycle(rate=activity * enzyme * atp * ni / (sodium + ni) * ko / (potassium + ko),
                 per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)


active = cell.stock(cytosol, "surface_atp1a4_atp1b1", U)
route = AlphaFourPump(enzyme=active, ni=ions.sodium_in, no=ions.sodium_out,
                      ki=ions.potassium_in, ko=ions.potassium_out,
                      atp=atp_c, adp=adp_c, pi=ions.phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional mature heterodimer pulse."),
    degradation(active, 0.1 / T, source="Borrow alpha1 surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
