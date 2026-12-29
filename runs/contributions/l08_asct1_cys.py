"""Human-GEM MAR05609. PMID 7896285 supports human ASCT1
specificity for alanine and cysteine. Restrict to a short inward
sodium drive as in l06_asct1. Keep reduced cysteine separate from
intact cystine exchange via xCT. Compare LAT2 countertransport
after varying cytosolic cysteine at fixed outside alanine. Count
one alanine and one sodium entering per reduced cysteine leaving.

Take the existing alanine/serine rates first and allocate their
unoccupied fraction on the respective serine face to cysteine.
With these assumptions each orientation remains bounded by the
original low-alanine rate at saturating serine. Use the shared
carrier insertion and loss, not total liver protein abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_asct1 import active, serine, outside, lat, pump
from runs.contributions.l08_lat2_gly import cysteine, cys_o
from runs.contributions.l09_turnover import Access


class AsctCysteine(Component):
    source = (
        "Assume l06_asct1 serine response scale 0.077 U also for "
        "cysteine as a proxy. Match 0.3/T low-load alanine clearance "
        "at 1 U carrier and 3 U outside sodium."
    )
    carrier: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    half = parameter(0.077 * U, within=(0.001, 1000))
    efficiency = parameter(0.1 / (U * U * T), nonnegative=True)
    _drive = efficiency * carrier * no
    release = cycle(
        rate=_drive * ao * ci / (ci + half) * (0.077 * U) / (si + 0.077 * U),
        per_cycle=[move(1, ao, ai), move(1, ci, co), move(1, no, ni)], publish_extent=True,
    )
    uptake = cycle(
        rate=_drive * ai * co / (co + half) * (0.077 * U) / (so + 0.077 * U),
        per_cycle=[move(1, ai, ao), move(1, co, ci), move(1, no, ni)], publish_extent=True,
    )


route = AsctCysteine(carrier=active, ai=lat.alanine, ao=lat.outside_ala, ci=cysteine, co=cys_o,
                     si=serine, so=outside, ni=pump.sodium_in, no=pump.sodium_out)
parts: tuple[Component, ...] = (route, Access(pool=cys_o).named("external_reduced_cysteine"))
start: dict[Stock, Quantity] = {}
