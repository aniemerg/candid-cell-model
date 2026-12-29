"""Human-GEM MAR06299, MAR06300, MAR06302, MAR06303,
MAR06305, MAR06309 and MAR06313. PMID 12807890 reconstituted human
SLC25A2 supports transport of both basic amino acids. Choose the
electroneutral cation pair, omitting the proposed extra proton.
Unlike ornithine/citrulline exchange neither substrate is neutral.
Use the existing ORC2 carrier and distinguish it from SLC25A29.

MAR05105. PMID 10417335 establishes ornithine/H+ exchange in
rat liver carrier preparations. Apply this mode to human ORC2 at
the same fractional turnover as lysine, assuming a proton-rich
outer face. Compare matrix OTC substrate and ATP synthase access
at fixed ornithine and varied gradient. One gradient unit is spent
per ornithine returned to cytosol on this branch.

MAR06321 allows lysine exit with an empty external amino acid site.
PMID 10417335 shows lysine/proton exchange in rat liver carrier.
Assume this mode for human ORC2 based on the unidirectional
transport in PMID 12807890. Each lysine passing to KARS1 without
an amino acid partner costs one gradient equivalent otherwise
available for ATP synthesis. Use the short inward proton drive only.

MAR06315. Histidine is modeled as neutral in the existing
ORC2 pulse. Pair its movement with the same proton equivalent
as citrulline so the two cancel on this branch. Compare HARS2
charging as cytosolic citrulline rises at fixed free histidine.
One histidine returning to cytosol releases one citrulline to OTC.
MAR06318 couples incoming citrulline to matrix ornithine release.
Compare OTC substrate with matched ORC1 and varying cytosolic
citrulline. The imported citrulline can support reverse OTC while
ornithine returns to cytosol, with one proton equivalent spent.
MAR06311 adds citrulline entry against arginine and its return.
Include the inverse lysine limb of MAR06305. Use one proton
equivalent moving with neutral citrulline, as in ORC1, to balance
the positive cargo. For export use reciprocal proton weighting at
a 1 U reference, with buffered matrix protons. Vary matrix arginine and compare RARS2 access and ASS1 substrate.
MAR06305 pairs inward citrulline and proton with outward lysine.
Compare ASS1 access as matrix lysine rises. Each citrulline
diverted to the matrix frees one cytosolic lysine.

At equal lysine supply compare RARS2 charging and AASS demand with
different ornithine loads. Each arginine entering costs a matrix
lysine and supplies cytosolic KARS1. Histidine competes with arginine
and feeds HARS2. Follow MAR06303 by assuming neutral histidine plus
one inward proton gradient equivalent per released basic amino acid.
MAR06313 uses a buffered outer proton and matrix buffering, matching
the gradient convention. Omit the extra GEM proton for MAR06302:
both lysine and ornithine are monocations. Compare OTC competition
when returning matrix ornithine for lysine versus histidine. Count
all three across both sides. Existing ORC2 turnover stays in l03_orc2.
The SLC25A15 copy and half-life estimates do not apply to this isoform.
"""
from cellmodel import form, spend, Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_orc1 import citrulline, inside as cit_m
from runs.contributions.l03_orc2 import active, outside, inside, lysine, lys_c
from runs.contributions.l03_rars2 import arginine as arg_m
from runs.contributions.l03_hars2 import his as his_m
from runs.contributions.l11_carns1 import his
from runs.contributions.l10_respiration import gradient
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_arg1 import arginine as arg_c


class ArginineEntry(Component):
    source = (
        "Borrow ORC2 symmetric scales, 1 mM/U and 1/T turnover. "
        "Use the remaining outer fraction after 0.4 mM ornithine "
        "occupancy and the same 0.32 mM lysine dependence. Assume "
        "symmetric apparent homo-exchange affinities. Keep "
        "these rates aligned with l03_orc2 when rescaling."
    )
    carrier: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    om: Stock = reads_amount(U)
    ac: Stock = reads_amount(U)
    am: Stock = reads_amount(U)
    lc: Stock = reads_amount(U)
    lm: Stock = reads_amount(U)
    hc: Stock = reads_amount(U)
    hm: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    cc: Stock = reads_amount(U)
    cm: Stock = reads_amount(U)
    # Assume half-maximal proton dependence at 1 U of common gradient.
    # Illustrative slow mode, one tenth of loaded countertransport.
    proton_mode = parameter(0.1, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.4 * U, within=(0.001, 1000))
    _available = carrier * (0.4 * U) / (0.4 * U + orn)
    # PMID 12807890, ORC2 homo-exchange Km in mM. Use citrulline
    # inhibition Ki 8.1 ± 1.2 mM as occupancy proxy only.
    _lys = half / (0.32 * U)
    _arg = half / (0.71 * U)
    _hist = half / (1.28 * U)
    _cit = half / (8.1 * U)
    _outer = half + _arg * ac + _hist * hc + _lys * lc + _cit * cc
    _inner = half + _arg * am + _lys * lm + om + _cit * cm + _hist * hm
    _base = turnover * _available / _outer / _inner
    _rate = _base * _lys
    orn_exit = cycle(rate=_base * proton_mode * half * om * drive / (1 * U + drive),
                     per_cycle=[move(1, om, orn), spend(1, drive)], publish_extent=True)
    lys_exit = cycle(rate=_rate * proton_mode * half * lm * drive / (1 * U + drive),
                     per_cycle=[move(1, lm, lc), spend(1, drive)], publish_extent=True)
    his_cit_in = cycle(rate=_base * _cit * cc * _hist * hm,
                       per_cycle=[move(1, cc, cm), move(1, hm, hc)], publish_extent=True)
    his_cit_out = cycle(rate=_base * _cit * cm * _hist * hc,
                        per_cycle=[move(1, cm, cc), move(1, hc, hm)], publish_extent=True)
    _cit_in = _base * _cit * cc * drive / (1 * U + drive)
    _cit_out = _base * _cit * cm * (1 * U) / (1 * U + drive)
    orn_cit_in = cycle(rate=_cit_in * om,
                       per_cycle=[move(1, cc, cm), move(1, om, orn), spend(1, drive)], publish_extent=True)
    arg_cit_in = cycle(rate=_cit_in * _arg * am,
                       per_cycle=[move(1, cc, cm), move(1, am, ac), spend(1, drive)], publish_extent=True)
    arg_cit_out = cycle(rate=_cit_out * _arg * ac,
                        per_cycle=[move(1, cm, cc), move(1, ac, am), form(1, drive)], publish_extent=True)
    lys_cit_out = cycle(rate=_cit_out * _lys * lc,
                        per_cycle=[move(1, cm, cc), move(1, lc, lm), form(1, drive)], publish_extent=True)
    cit_in = cycle(rate=_cit_in * _lys * lm,
                   per_cycle=[move(1, cc, cm), move(1, lm, lc), spend(1, drive)],
                   publish_extent=True)
    return_orn_his = cycle(rate=_base * _hist * hc * om * drive / (1 * U + drive),
                           per_cycle=[move(1, hc, hm), move(1, om, orn), spend(1, drive)],
                           publish_extent=True)
    return_orn_lys = cycle(rate=_rate * lc * om,
                           per_cycle=[move(1, lc, lm), move(1, om, orn)], publish_extent=True)
    return_arg = cycle(rate=_base * _hist * hc * _arg * am * drive / (1 * U + drive),
                       per_cycle=[move(1, hc, hm), move(1, am, ac), spend(1, drive)],
                       publish_extent=True)
    histidine_in = cycle(rate=_rate * _hist * hc * lm * drive / (1 * U + drive),
                         per_cycle=[move(1, hc, hm), move(1, lm, lc), spend(1, drive)],
                         publish_extent=True)
    reverse = cycle(rate=_rate * _arg * am * lc, per_cycle=[move(1, am, ac), move(1, lc, lm)],
                    publish_extent=True)
    exchange = cycle(rate=_rate * _arg * ac * lm,
                     per_cycle=[move(1, ac, am), move(1, lm, lc)], publish_extent=True)


route = ArginineEntry(carrier=active, orn=outside, om=inside, ac=arg_c, am=arg_m, lc=lys_c, lm=lysine,
                      hc=his, hm=his_m, drive=gradient, cc=citrulline, cm=cit_m)
parts: tuple[Component, ...] = (route, Access(pool=citrulline).named("cytosolic_citrulline_access"),
                               Access(pool=his_m).named("matrix_histidine_access"),
                               Access(pool=arg_m).named("matrix_free_arg_access"))
start: dict[Stock, Quantity] = {}
