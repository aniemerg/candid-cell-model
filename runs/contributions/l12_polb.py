"""P06746, RHEA:22508. PMID 9614142 examines human POLB lyase
activity. The reported DNA Km values (0.3 micromolar intact AP,
0.5 micromolar preincised AP) do not describe polymerase dCTP affinity.
Use only preincised sites requiring one cytidine. Assume removal before
filling and a common enzyme occupancy budget. No ligation inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dctd import dctp
from runs.contributions.l05_dtd1 import ppi
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ShortPatch(Component):
    source = (
        "Assume rapid nucleocytosolic metabolite exchange as in l10_cmg. "
        "Use illustrative 1 U half-scales throughout, without mapping U "
        "to molarity. At unit single DNA input and saturating nucleotide "
        "match a 1/T per-enzyme reference turnover for each activity. "
        "Buffer Mg and protons. Lump released unsaturated sugar phosphate."
    )
    enzyme: Stock = reads_amount(U)
    incised: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    nick: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    dna_half = parameter(1 * U, within=(0.001, 1000))
    nt_half = parameter(1 * U, within=(0.001, 1000))
    lyase = parameter(2 / T, nonnegative=True)
    polymerase = parameter(2 / T, nonnegative=True)
    _occupancy = enzyme / (dna_half + incised + gap)
    clear = cycle(rate=lyase * _occupancy * incised,
                  per_cycle=[move(1, incised, gap), form(1, fragment)], publish_extent=True)
    fill = cycle(rate=polymerase * _occupancy * gap * nucleotide / (nt_half + nucleotide),
                 per_cycle=[move(1, gap, nick), spend(1, nucleotide), form(1, released)],
                 publish_extent=True)


enzyme, incised, gap, nick, fragment = (
    cell.stock(nucleus, name, U) for name in (
        "active_polb", "preincised_ap_cytidine_sites", "single_cytidine_gaps",
        "polb_filled_nicks", "polb_released_sugar_phosphate",
    )
)
repair = ShortPatch(enzyme=enzyme, incised=incised, gap=gap, nick=nick,
                    fragment=fragment, nucleotide=dctp, released=ppi)
parts: tuple[Component, ...] = (
    repair,
    synthesis(enzyme, 0.05 * U / T, source="Assume effective nuclear supply balances 1 U."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T mean active lifetime."),
)
# Pulse incised sites. Count each nick once in the site and cytidine totals.
start: dict[Stock, Quantity] = {enzyme: 1 * U, incised: 0 * U, gap: 0 * U, nick: 0 * U, fragment: 0 * U}
