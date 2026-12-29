"""OPM-Q15078-P10636. CDK5R1 p35 activates CDK5, which transfers
phosphate. PMC6742280 assays brain p35/CDK5 on tau. PMID 16519508
supports Ser235 priming before Thr231 phosphorylation by GSK3B in
HEK293 cells. Assume membrane-facing active p35/CDK5 sees soluble tau
and the untagged FBXO17 client is kinase competent. No new GSK3B.

At fixed CDK5 complex vary FBXO17 and compare doubly marked occupancy
with MAP7D2 capture. Count each free and bound form once in 4R tau,
each bound form once in tracks. Count one ATP-derived phosphate per
primed tau and two per doubly marked tau. Short pulse without stripping
or additional MARK1 modification of these cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_mark1 import bare, tau
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l01_dcx import kinase as active


class TauPriming(Component):
    source = (
        "PMID 16519508. Assume sequential encounters without stable "
        "kinase sequestration. Borrow MARK1 rate for both steps and "
        "the PHKG1 access scale of two uses per T."
    )
    cdk: Stock = reads_amount(U)
    gsk: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(primed, capacity=limit * primed, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * cdk * free * atp,
                  per_cycle=[move(1, free, primed), move(1, atp, adp)], publish_extent=True)
    finish = cycle(rate=activity * gsk * primed * atp,
                   per_cycle=[move(1, primed, double), move(1, atp, adp)], publish_extent=True)


class MarkedTracks(Component):
    source = (
        "Arch Biochem Biophys PII S000398619890813X: smaller binding "
        "penalty for Ser235 than Thr231 in kinase combination assays. "
        "Illustrate as 0.9 and 0.6 of basal capture with unchanged "
        "2 T residence. Assumed rates, no conversion of fractions to Kd."
    )
    tracks: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    weak = parameter(0.9 / (U * T), nonnegative=True)
    weaker = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind_one = cycle(rate=weak * primed * tracks,
                     per_cycle=[move(1, tracks, first), spend(1, primed)])
    bind_two = cycle(rate=weaker * double * tracks,
                     per_cycle=[move(1, tracks, second), spend(1, double)])
    release_one = cycle(rate=off * first, per_cycle=[move(1, first, tracks), form(1, primed)])
    release_two = cycle(rate=off * second, per_cycle=[move(1, second, tracks), form(1, double)])


primed, double, first, second = (
    cell.stock(cytosol, name, U) for name in (
        "tau_4r_ps235", "tau_4r_ps235_pt231",
        "lattice_tau_4r_ps235", "lattice_tau_4r_ps235_pt231",
    )
)
parts: tuple[Component, ...] = (
    TauPriming(cdk=active, gsk=client, free=tau, primed=primed, double=double, atp=atp_c, adp=adp_c),
    MarkedTracks(tracks=bare, primed=primed, double=double, first=first, second=second),
    # Lattice capture here and the Thr231 reset in l12b_tau_calcineurin_sites
    # both claim the doubly marked form, which carried no allocation policy.
    # Add the one policy here, in the owner's file, matching the primed pool.
    Access(pool=double).named("tau_ps235_pt231_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primed, double, first, second)}
