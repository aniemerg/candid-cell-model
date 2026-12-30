"""Two CECR2-containing assemblies spend ATP on the shared array cohort.

Complex Portal CPX-446 and CPX-25738. PMIDs 15640247 and 28801535.
One assembled CECR2 and SMARCA1 isoform 1 pair counts as one motor.
The second population contains CECR2 and SMARCA5. The human entries
P28370-1 and O60264 support RHEA:13065. CPX-25738 uses paralogy,
and the two association records give no relative turnover. Assume
the same generic array eligibility for both. No target specificity,
histone removal or transcriptional response is assigned.

Use the nuclear spacing substrate and product of l07_chrac1. Assume
rapid nucleocytosolic ATP, ADP and phosphate exchange. Borrow the
order of the CHRAC rate at unit inputs, 0.4/T per motor, as an
illustrative hydrolysis ceiling. Scale that ceiling separately for
each variant. Assume a common 1 U site midpoint and 1 U ATP
midpoint. Approximate sequential ATP use by its throughput budget
of 2 ATP per effective repositioning, without a distance calibration.
Both sites and ATP must be present. The array owner already shares
unspaced sites with ACF and CHRAC. Reversible motor assembly and
free-chain turnover remain with the existing owners.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.bl_cpx_446 import pair as cerf1
from runs.contributions.bl_cpx_25738 import pair as cerf5
from runs.contributions.l07_chrac1 import after, before
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c


class CerfSpacing(Component):
    source = (
        "CPX-446, CPX-25738. ATP-driven repositioning is an effective "
        "array step. PMIDs 15640247, 12972596 and 28801535. "
        "Borrow a time scale only. Assume buffered water and protons."
    )
    snf2l_pair: Stock = reads_amount(U)
    snf2h_pair: Stock = reads_amount(U)
    unspaced: Stock = reads_amount(U)
    spaced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    snf2l_turnover = parameter(0.4 / T, nonnegative=True)
    snf2h_turnover = parameter(0.2 / T, nonnegative=True)
    site_half = parameter(1 * U, within=(0.001, 1000))
    atp_half = parameter(1 * U, within=(0.001, 1000))
    _sites = unspaced / (site_half + unspaced)
    _fuel = atp / (atp_half + atp)
    _completion = _sites * _fuel / 2
    space_snf2l = cycle(
        rate=snf2l_turnover * snf2l_pair * _completion,
        per_cycle=[move(1, unspaced, spaced), move(2, atp, adp), form(2, phosphate)],
        publish_extent=True,
    )
    space_snf2h = cycle(
        rate=snf2h_turnover * snf2h_pair * _completion,
        per_cycle=[move(1, unspaced, spaced), move(2, atp, adp), form(2, phosphate)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    CerfSpacing(
        snf2l_pair=cerf1, snf2h_pair=cerf5, unspaced=before, spaced=after,
        atp=atp_c, adp=adp_c, phosphate=phosphate_c,
    ).named("cerf_array_spacing"),
)
start: dict[Stock, Quantity] = {}
