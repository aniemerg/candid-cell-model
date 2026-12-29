"""MAR04263 RHEA:11801. Compare NMNAT2 ATP use at matched NAD+
with and without access to free dinucleotides by cytosolic NUDT12.
One cleavage returns one AMP and one nicotinamide nucleotide of the
same oxidation state. Only oxidized NMN enters the existing salvage.
RNA cleavage remains separate and does not itself consume free NAD.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l06_nudt12 import active, released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FreeDinucleotides(Component):
    source = (
        "PMID 12790796 recombinant human NUDT12 NAD+/NADH Km 190/11 "
        "µM, kcat 10.5/11 per second. Use 100 µM/U and ratio only, "
        "1/T reduced maximum. PMC6527130 cytoplasmic RNA pool. "
        "Access to free NAD(H) uncertain, set fraction from zero to "
        "a small value for a dilute comparison with negligible RNA "
        "displacement. Ignore NADPH at low loading. Buffer metal, "
        "water and H+. No use of peroxisomal NAD."
    )
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    adenylate: Stock = reads_amount(U)
    nmn: Stock = reads_amount(U)
    nmnh: Stock = reads_amount(U)
    accessible = parameter(0, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    _a = oxidized / (1.9 * U)
    _b = reduced / (0.11 * U)
    _available = turnover * accessible * enzyme / (1 + _a + _b)
    release_nmn = cycle(rate=(10.5 / 11) * _available * _a,
                        per_cycle=[move(1, oxidized, nmn), form(1, adenylate)], publish_extent=True)
    release_nmnh = cycle(rate=_available * _b,
                         per_cycle=[move(1, reduced, nmnh), form(1, adenylate)], publish_extent=True)


nmnh = cell.stock(cytosol, "nmnh", U)
route = FreeDinucleotides(enzyme=active, oxidized=nad, reduced=nadh, adenylate=amp,
                          nmn=released, nmnh=nmnh)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {nmnh: 0 * U}
