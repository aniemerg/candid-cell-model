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
    second_methyl: Stock = reads_amount(U)
    second_alcohol: Stock = reads_amount(U)
    second_aldehyde: Stock = reads_amount(U)
    second_acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    _rate = activity * enzyme * gas * red / (
        1 * U + methyl + alcohol + aldehyde + second_methyl + second_alcohol + second_aldehyde
    )
    hydroxylate = cycle(rate=_rate * methyl,
                        per_cycle=[move(1, methyl, alcohol), spend(1, gas), move(2, red, ox)])
    oxidize = cycle(rate=_rate * alcohol,
                    per_cycle=[move(1, alcohol, aldehyde), spend(1, gas), move(2, red, ox)])
    finish = cycle(rate=_rate * aldehyde,
                   per_cycle=[move(1, aldehyde, acid), spend(1, gas), move(2, red, ox)],
                   publish_extent=True)
    second_start = cycle(rate=_rate * second_methyl,
                         per_cycle=[move(1, second_methyl, second_alcohol), spend(1, gas), move(2, red, ox)])
    second_oxidize = cycle(rate=_rate * second_alcohol,
                           per_cycle=[move(1, second_alcohol, second_aldehyde), spend(1, gas), move(2, red, ox)])
    second_finish = cycle(rate=_rate * second_aldehyde,
                          per_cycle=[move(1, second_aldehyde, second_acid), spend(1, gas), move(2, red, ox)])


# MAR01570. J Lipid Res S0022-2275(23)00035-4 Fig. 1 supports two
# passes to zymosterol. Compare DHCR24 and EBP flux on that shared pool.
# Per T-MAS lose two carbons to CO2, reduce two NAD and oxidize two
# NADPH. Assume dilute sterol occupancy as in l10_nsdhl, no channeling.
from runs.contributions.l10_bloch import zymosterol
from runs.contributions.l10_nsdhl import nsdhl, hsd, gas, nad, nadh, nadp, nadph, route as c4
from cellmodel import form


class CarboxysterolRemoval(Component):
    source = "Reuse NSDHL binding and HSD17B7 kinetics for both delta24 substrates."
    enzyme: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    _fraction = acceptor / (acceptor + 1.515 * U + (151.5 / 21.4) * reduced)
    remove = cycle(rate=c4.oxidation * enzyme * substrate * _fraction,
                   per_cycle=[move(1, substrate, ketone), move(1, acceptor, reduced), form(1, carbon)],
                   publish_extent=True)
    restore = cycle(rate=c4.reduction * reductase * ketone * donor,
                    per_cycle=[move(1, ketone, product), move(1, donor, oxidized)], publish_extent=True)


active, alcohol, aldehyde, acid = (cell.stock(cytosol, name, U) for name in (
    "er_active_msmo1", "er_t_mas_4alpha_hydroxymethyl", "er_t_mas_4alpha_formyl",
    "er_t_mas_4alpha_carboxyl",
))
first_keto, mono, hydroxy, formyl, carboxy, zymosterone = c28_path = tuple(
    cell.stock(cytosol, "er_" + name, U) for name in (
        "4_methylzymosterone", "4_methylzymosterol", "4_hydroxymethylzymosterol",
        "4_formylzymosterol", "4_carboxyzymosterol", "zymosterone",
    )
)
route = MethylsterolOxidation(enzyme=active, methyl=diene, alcohol=alcohol, aldehyde=aldehyde,
                              second_methyl=mono, second_alcohol=hydroxy,
                              second_aldehyde=formyl, second_acid=carboxy,
                              acid=acid, gas=oxygen, red=reduced, ox=oxidized)
parts: tuple[Component, ...] = (
    route,
    *(CarboxysterolRemoval(enzyme=nsdhl, reductase=hsd, substrate=substrate, ketone=keto,
                           product=product, carbon=gas, acceptor=nad, reduced=nadh,
                           donor=nadph, oxidized=nadp).named(name)
      for substrate, keto, product, name in (
          (acid, first_keto, mono, "first_c4_removal"),
          (carboxy, zymosterone, zymosterol, "second_c4_removal"),
      )),
    synthesis(active, 0.1 * U / T, source="Assume balanced assembly at unit stock."),
    degradation(active, 0.1 / T, source="Borrow SC5D 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, alcohol: 0 * U, aldehyde: 0 * U, acid: 0 * U}
start.update({s: 0 * U for s in c28_path})
