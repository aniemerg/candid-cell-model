"""Human-GEM MAR06031. PMID 22878645, expressed MCT1 transports
both acetate and formate in oocytes. This does not establish an
obligatory exchange. Approximate a pair of opposite proton-coupled
trips as a single event, cancelling the proton movements. Omit
unpaired short-chain acid transport. Compare acetate for ACSS2
as external formate varies with an equal lactate load. Each acid
is separately conserved between cytosol and bath.

Use existing MCT1 amounts and lifetime. Whole hepatocyte copies
do not specify the fraction in an active surface complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l10_mct1 as mct
from runs.contributions.l05_lss import formate
from runs.contributions.l06_acy1 import acetate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PairedTrips(Component):
    source = (
        "Reserve nominal l10_mct1 lactate occupancy first. Two translocations "
        "per T leave at most one pair per T. Assume independent acid binding "
        "with formate tenfold weaker than acetate for sensitivity (poor "
        "substrate, Halestrap and Meredith 2004), symmetric 1 U proton scales."
    )
    active: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    fi: Stock = reads_amount(U)
    fo: Stock = reads_amount(U)
    pair_rate = parameter(1 / T, nonnegative=True)
    ka = parameter(1 * U, within=(0.001, 1000))
    kf = parameter(10 * U, within=(0.001, 1000))
    _free = (1 * U + hi + ho) / (1 * U + hi + ho + (hi * li + ho * lo) / (1 * U))
    _ready = pair_rate * active * _free * hi / (hi + 1 * U) * ho / (ho + 1 * U)
    _scale = _ready / (1 + ai / ka + fi / kf) / (1 + ao / ka + fo / kf)
    export_acetate = cycle(rate=_scale * ai / ka * fo / kf,
                           per_cycle=[move(1, ai, ao), move(1, fo, fi)], publish_extent=True)
    import_acetate = cycle(rate=_scale * ao / ka * fi / kf,
                           per_cycle=[move(1, ao, ai), move(1, fi, fo)], publish_extent=True)


ac_out = cell.stock(cytosol, "acetate_outside", U)
form_out = cell.stock(cytosol, "formate_outside", U)
route = PairedTrips(active=mct.active, li=mct.lactate, lo=mct.outside, hi=mct.h_in, ho=mct.h_out,
                    ai=acetate, ao=ac_out, fi=formate, fo=form_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ac_out: 0 * U, form_out: 0 * U}
