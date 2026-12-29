"""MAR06570 RHEA:43389. At matched ITPKB and INPP5A input,
compare IPMK delivery and free inositol supply to CDIPT. Each
complete passage retains one ring and releases two phosphates
before IMPA1. Soluble Ins(3,4)P2 never enters a lipid patch.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_inpp1 import active, ip2
from runs.contributions.l10_isyna1 import mono
from runs.contributions.l10_itpk1_branch import three
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp4a import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleInositolReturn(Component):
    source = (
        "PMID 2824473 calf brain INPP1 apparent Ins134P3 Km 20 µM "
        "at l10_inpp1 scale 0.4 µM/U. Use its 1/T capacity left by "
        "Ins14P2 with buffered Mg. Q96PE3 PMID 7608176 supports "
        "Ins34P2 cleavage. Assume soluble access to early endosomal "
        "INPP4A at low lipid occupancy and 1/T per unit enzyme, "
        "water buffered. Exclude direct 4-cleavage of Ins134P3."
    )
    one: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    tris: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    _free = one * (11.25 * U) / (11.25 * U + other)
    first = cycle(rate=maximum * _free * tris / (50 * U + tris),
                  per_cycle=[move(1, tris, bis), form(1, pi)], publish_extent=True)
    second = cycle(rate=activity * four * bis,
                   per_cycle=[move(1, bis, mono), form(1, pi)], publish_extent=True)


bis = cell.stock(cytosol, "inositol_34_bisphosphate", U)
route = SolubleInositolReturn(one=active, four=enzyme, other=ip2, tris=three,
                              bis=bis, mono=mono, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bis: 0 * U}
