"""Use T-MAS supplied by l05_lss and l02_tm7sf2 (MAR00101).

Compare SC5D flux at matched lathosterol with or without a CYP51A1
pulse. Each C29 sterol reaching the carboxyl state consumes three O2
and six reduced b5 equivalents. No carbon leaves until decarboxylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_sc5d import reduced, oxidized
from runs.contributions.l02_tm7sf2 import diene
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MethylsterolOxidation(Component):
    source = (
        "MSMO1_HUMAN EC 1.14.18.9, PMID 21285510. Apply three b5-dependent "
        "oxidations to the delta24 series, buffering protons and water. "
        "Assume dissociable intermediates with equal 1 U binding scales, "
        "1/T turnover at unit O2 and two reduced b5 units per SC5D convention. "
        "No mapping from total TM7SF2 copies to MSMO1 abundance."
    )
    enzyme: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    _rate = activity * enzyme * gas * red / (1 * U + methyl + alcohol + aldehyde)
    hydroxylate = cycle(rate=_rate * methyl,
                        per_cycle=[move(1, methyl, alcohol), spend(1, gas), move(2, red, ox)])
    oxidize = cycle(rate=_rate * alcohol,
                    per_cycle=[move(1, alcohol, aldehyde), spend(1, gas), move(2, red, ox)])
    finish = cycle(rate=_rate * aldehyde,
                   per_cycle=[move(1, aldehyde, acid), spend(1, gas), move(2, red, ox)],
                   publish_extent=True)


active, alcohol, aldehyde, acid = (cell.stock(cytosol, name, U) for name in (
    "er_active_msmo1", "er_t_mas_4alpha_hydroxymethyl", "er_t_mas_4alpha_formyl",
    "er_t_mas_4alpha_carboxyl",
))
route = MethylsterolOxidation(enzyme=active, methyl=diene, alcohol=alcohol, aldehyde=aldehyde,
                              acid=acid, gas=oxygen, red=reduced, ox=oxidized)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume balanced assembly at unit stock."),
    degradation(active, 0.1 / T, source="Borrow SC5D 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, alcohol: 0 * U, aldehyde: 0 * U, acid: 0 * U}
