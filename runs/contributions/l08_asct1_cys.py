"""Human-GEM MAR05609. PMID 7896285 supports human ASCT1
specificity for alanine and cysteine. Restrict to a short inward
sodium drive as in l06_asct1. Keep reduced cysteine separate from
intact cystine exchange via xCT. Compare LAT2 countertransport
after varying cytosolic cysteine at fixed outside alanine. Count
one alanine and one sodium entering per reduced cysteine leaving.

MAR07753. PMC11123841 Fig 1A gives a trans-4-hydroxy-L-proline
current midpoint of 17.1 ± 0.8 µM for expressed SLC1A4. Borrow
as an occupancy scale on both sides at 1 mM/U. The current is
a proxy, not a measure of net substrate transfer. Compare AARS1
substrate as this free cytosolic isomer varies. No automatic
access to matrix PRODH2 or conversion of the cis isomer.

MAR05639. Choose ASCT1 rather than SLC1A5 given the latter's
cysteine specificity issue (PII S0014579315009357). Compare SHMT1
access at fixed extracellular serine and varying reduced cysteine.
Account for each cytosolic Cys lost in the outside pool or LAT2
return. Assume equal entry efficiencies for serine and alanine
in the dilute external substrate limit.

MAR05644. doi:10.1152/physrev.00001.2024 lists L-threonine
among system ASC substrates. Borrow the serine scale for Thr
on the inner face. Compare YRDC demand met at fixed threonine
input. One Thr goes to the SNAT2 bath per paired serine entry.

Take the existing alanine/serine rates first and allocate their
unoccupied fraction on the respective serine face to competing substrates.
With these assumptions each orientation remains bounded by the
original low-load rate at saturating serine. Use the shared
carrier insertion and loss, not total liver protein abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_asct1 import active, serine, outside, lat, pump
from runs.contributions.l06_snat2 import thr, outside as thr_out
from runs.contributions.l08_lat2_gly import cysteine, cys_o
from runs.contributions.l09_turnover import Access


from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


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
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    kh = parameter(0.0171 * U, within=(0.001, 1000))
    half = parameter(0.077 * U, within=(0.001, 1000))
    efficiency = parameter(0.1 / (U * U * T), nonnegative=True)
    _drive = efficiency * carrier * no
    _entry = _drive / (1 + ci / half + ti / half + hi / kh) * (0.077 * U) / (si + 0.077 * U)
    _in = _entry * ao
    _out = _drive * ai / (1 + co / half + ho / kh) * (0.077 * U) / (so + 0.077 * U)
    send_thr = cycle(
        rate=_entry * so * ti / half,
        per_cycle=[move(1, so, si), move(1, ti, to), move(1, no, ni)], publish_extent=True,
    )
    take_serine = cycle(
        rate=_entry * so * ci / half,
        per_cycle=[move(1, so, si), move(1, ci, co), move(1, no, ni)], publish_extent=True,
    )
    export_hyp = cycle(
        rate=_in * hi / kh,
        per_cycle=[move(1, ao, ai), move(1, hi, ho), move(1, no, ni)], publish_extent=True,
    )
    import_hyp = cycle(
        rate=_out * ho / kh,
        per_cycle=[move(1, ai, ao), move(1, ho, hi), move(1, no, ni)], publish_extent=True,
    )
    release = cycle(
        rate=_in * ci / half,
        per_cycle=[move(1, ao, ai), move(1, ci, co), move(1, no, ni)], publish_extent=True,
    )
    uptake = cycle(
        rate=_out * co / half,
        per_cycle=[move(1, ai, ao), move(1, co, ci), move(1, no, ni)], publish_extent=True,
    )


hyp = cell.stock(cytosol, "trans_4_hydroxyproline", U)
hyp_out = cell.stock(cytosol, "outside_trans_4_hydroxyproline", U)
route = AsctCysteine(carrier=active, ai=lat.alanine, ao=lat.outside_ala, ci=cysteine, co=cys_o,
                     si=serine, so=outside, ni=pump.sodium_in, no=pump.sodium_out,
                     hi=hyp, ho=hyp_out, ti=thr, to=thr_out)
parts: tuple[Component, ...] = (route, Access(pool=cys_o).named("external_reduced_cysteine"))
start: dict[Stock, Quantity] = {hyp: 0 * U, hyp_out: 0 * U}
