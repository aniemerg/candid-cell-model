"""Optional alpha3-beta1-FXYD6 surface cohort alongside alpha1.

P13637 RHEA:18353. PMID 36075933 reconstituted the human 1:1:1
complex. Use apparent activation constants 9.2 mM Na and 0.4 mM K
as independent half responses at a common illustrative 5 mM/U scale.
No additional FXYD gain. Compare GlyT2 uptake with matched extracellular
glycine and different alpha3 amounts. Three sodium leave, two potassium
enter, and one ATP gives ADP and phosphate per completed cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l10_nak as ions
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaThreePump(Component):
    source = (
        "Assume forward operation, buffered water and protons, linear "
        "ATP dependence and no explicit voltage. Choose 0.25 U/T at "
        "unit enzyme and ATP with saturated ions to approach the alpha1 "
        "reference flux at 3 U internal sodium and 2 U external potassium."
    )
    enzyme: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    sodium = parameter(1.84 * U, within=(0.001, 1000))
    potassium = parameter(0.08 * U, within=(0.001, 1000))
    activity = parameter(0.25 / (U * T), nonnegative=True)
    pump = cycle(rate=activity * enzyme * atp * ni / (sodium + ni) * ko / (potassium + ko),
                 per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)


active = cell.stock(cytosol, "surface_atp1a3_atp1b1_fxyd6", U)
route = AlphaThreePump(enzyme=active, ni=ions.sodium_in, no=ions.sodium_out,
                       ki=ions.potassium_in, ko=ions.potassium_out,
                       atp=atp_c, adp=adp_c, pi=ions.phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional assembled surface cohort.")
loss = degradation(active, 0.1 / T, source="Borrow illustrative alpha1 surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}

parts = (*parts, *shared_draws(active))
