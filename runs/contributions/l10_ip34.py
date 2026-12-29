"""MAR06570 RHEA:43389. At matched ITPKB and INPP5A input,
compare IPMK delivery and free inositol supply to CDIPT. Each
complete passage retains one ring and releases two phosphates
before IMPA1. Soluble Ins(3,4)P2 never enters a lipid patch.
MAR08802 adds a parallel route through Ins(1,3)P2 and Ins(1)P.
Compare its clearance with and without endosomal MTM1 recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_inpp1 import active, ip2
from runs.contributions.l10_impa1 import mono as one_p
from runs.contributions.l10_mtm1 import active as mtm1, bis as patch, reaction as lipid
from runs.contributions.l10_isyna1 import mono
from runs.contributions.l10_itpk1_branch import three
from runs.contributions.l09_turnover import Access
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
        "INPP4A at low lipid occupancy. PMID 2153145 calf brain "
        "competitive Ki 27 µM for Ins134P3, assume common midpoint "
        "67.5 U and equal 1/T maxima. MAR08802 RHEA:57841, "
        "PMC4727428 recombinant MTM1 soluble activity 10-20 fold "
        "below PI3P. Assume 1/15 turnover on unrecruited enzyme, "
        "1 U midpoint. Buffer water. Keep MTM1 supply independent "
        "of uncertain whole-hepatocyte active fraction."
    )
    one: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    tris: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    one_p: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    recruiting: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    midpoint = parameter(67.5 * U, within=(0.001, 1000))
    _shared = activity * four / (midpoint + tris + bis)
    _soluble = phosphatase * (0.25 * U) / (0.25 * U + recruiting)
    _free = one * (11.25 * U) / (11.25 * U + other)
    first = cycle(rate=maximum * _free * tris / (50 * U + tris),
                  per_cycle=[move(1, tris, bis), form(1, pi)], publish_extent=True)
    second = cycle(rate=_shared * bis,
                   per_cycle=[move(1, bis, mono), form(1, pi)], publish_extent=True)
    divert = cycle(rate=_shared * tris,
                   per_cycle=[move(1, tris, alternative), form(1, pi)], publish_extent=True)
    recover = cycle(rate=(1 / 15) * lipid.turnover * _soluble * alternative / (1 * U + alternative),
                    per_cycle=[move(1, alternative, one_p), form(1, pi)], publish_extent=True)


bis = cell.stock(cytosol, "inositol_34_bisphosphate", U)
alternative = cell.stock(cytosol, "inositol_13_bisphosphate", U)
route = SolubleInositolReturn(one=active, four=enzyme, other=ip2, tris=three,
                              alternative=alternative, one_p=one_p, phosphatase=mtm1, recruiting=patch,
                              bis=bis, mono=mono, pi=phosphate_c)
# The Ins(1,3)P2 declared here is cleared by the weak soluble MTM1 activity
# above and, since R-HSA-6809565 was wired, by the MTMR7:MTMR9 complex in
# l10_mtmr7_soluble, so the pool is contested and needs the one policy it
# lacked. It lives here, where the stock is declared. No import of that module
# is added, so nothing points back into it.
parts: tuple[Component, ...] = (route, Access(pool=alternative).named("inositol_13_p2_access"))
start: dict[Stock, Quantity] = {bis: 0 * U, alternative: 0 * U}
