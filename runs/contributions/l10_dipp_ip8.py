"""R-HSA-2023973. DIPPs take the 5-beta-phosphate off 1,5-IP8.

At equal 5-IP7 and PPIP5K supply compare 1,5-IP8, and so XPR1 phosphate
export in l06_ppip5k2, with and without DIPP action on IP8. Until now
IP8 left only through the PPIP5K phosphatase domains, back to 5-IP7.
Here it also leaves to 1-IP7, which PPIP5K2 erases to IP6 or IP6K1
returns to IP8 in l10_cyto_ip8. Each hydrolysis frees one phosphate
into the pool that GAPDH and XPR1 use and keeps the inositol ring. The
enzymes are the same DIPP stocks that hydrolyze 5-IP7 and PP-InsP4 and
are retained.

R-HSA-2023971. The same DIPPs then take the 1-beta-phosphate off 1-IP7
and return IP6. Compare how long 1-IP7 lasts for IP6K1 to carry it back
to IP8 as DIPP amounts vary. This competes with the PPIP5K2 erasure in
l10_cyto_ip8 and frees one more phosphate. Two DIPP steps take IP8 to
IP6 and release two phosphates in all.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ppip5k2 import ip8
from runs.contributions.l10_cyto_ip8 import ip7 as one_ip7
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip6, ip7 as five_ip7, nudt4
from runs.contributions.l10_nudt10 import active as nudt10
from runs.contributions.l10_nudt11 import active as nudt11
from runs.contributions.l11_nudt3 import enzyme as nudt3


class FiveBetaRemoval(Component):
    source = (
        "Reactome R-HSA-2023973 with O95989, Q9NZJ9, Q8NFP7 and "
        "Q96G61. Kilari et al. 2013 FEBS Lett 587:3464 (PMID "
        "24021644), recombinant human DIPPs: each enzyme has similar "
        "Km for 1-InsP7, 5-InsP7 and InsP8 (35 to 148 nM), kcat for "
        "InsP8 equals that for 5-InsP7, DIPP1 is 10 to 60 times more "
        "active than DIPP2 and DIPP3, and InsP8 dephosphorylation goes "
        "preferentially through 1-InsP7. "
        "Borrowed: each enzyme keeps the midpoint and turnover its own "
        "module uses for 5-IP7 (l10_nudt4, l10_nudt10, l10_nudt11). "
        "DIPP1 keeps its l11_nudt3 1/T turnover, 20 times DIPP2, and "
        "the 0.52 U 5-IP7 midpoint that l12_ip6k2 uses for it. "
        "Assumed: all flux goes through 1-IP7, and 5-IP7 competes for "
        "the same site with the same midpoint. The 5-IP7 laws in those "
        "modules do not yet carry the reciprocal term, which matters "
        "only when IP8 is comparable to their midpoints. Mg and water "
        "are buffered."
    )
    enzyme: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.1 * U, within=(0.001, 1000))
    turnover = parameter(0.05 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * eight / (km + eight + competitor),
        per_cycle=[move(1, eight, seven), form(1, pi)], publish_extent=True,
    )


class OneBetaRemoval(Component):
    source = (
        "Reactome R-HSA-2023971 with the same four DIPPs. Kilari et "
        "al. 2013 (PMID 24021644): similar Km for 1-InsP7 as for the "
        "other substrates and the highest kcat of the three, in the "
        "order 1-InsP7 > 5-InsP7 = InsP8 for every enzyme. The size of "
        "the difference is not taken from the paper. "
        "Borrowed: each enzyme's 5-IP7 midpoint as above. "
        "Assumed: twice its 5-IP7 turnover, a replaceable factor that "
        "only carries the measured rank order. 5-IP7 and IP8 compete "
        "with the same midpoint. Mg and water are buffered."
    )
    enzyme: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.1 * U, within=(0.001, 1000))
    turnover = parameter(0.1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * seven / (km + seven + competitor + other),
        per_cycle=[move(1, seven, six), form(1, pi)], publish_extent=True,
    )


_dipps = (
    ("nudt3", nudt3, 0.52 * U, 1 / T),
    ("nudt4", nudt4, 0.1 * U, 0.05 / T),
    ("nudt10", nudt10, 0.88 * U, 0.05 / T),
    ("nudt11", nudt11, 0.53 * U, 0.1 / T),
)
parts: tuple[Component, ...] = (
    *(FiveBetaRemoval(enzyme=enzyme, eight=ip8, seven=one_ip7, competitor=five_ip7, pi=phosphate_c,
                      km=km, turnover=turnover).named(f"l10_{label}_ip8_five_beta")
      for label, enzyme, km, turnover in _dipps),
    *(OneBetaRemoval(enzyme=enzyme, seven=one_ip7, six=ip6, competitor=five_ip7, other=ip8,
                     pi=phosphate_c, km=km, turnover=2 * turnover).named(f"l10_{label}_one_ip7_beta")
      for label, enzyme, km, turnover in _dipps),
)
start: dict[Stock, Quantity] = {}
