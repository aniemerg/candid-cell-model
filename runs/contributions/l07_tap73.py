"""GMNC-E2F5-TP73 feedback competes for GMNC with MCIDAS induction.

R-HSA-9960763 and PMID 31028178 support E2F5-GMNC-p73 association
and activation of the TP73 promoter. Use one E2F5-DP1 pair, one GMNC
dimer from the E2F4 branch and one TAp73 tetramer. Resolve the
multiciliated context only, with no other TP73 targets inferred.

An initial tetramer permits feedback at the expense of GMNC available
to the E2F4-dependent MCIDAS and FOXJ1 arms. Translation supplies
single chains. Count four chains per tetramer through complex formation
and promoter occupancy. MCIDAS-E2F4 can supply the initial transcripts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_foxj1 import AirwayDock, AirwayOutput
from runs.contributions.l07_gmnc import dimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_mcidas import assembled as multicilin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class P73Assembly(Component):
    source = "Assume two pairwise steps at 1/(U T) as for TFAP2A, stable assemblies during induction."
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=k * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    complete = cycle(rate=k * pair * pair, per_cycle=[spend(2, pair), form(1, tetramer)])


class GmncFeedback(BAF45Binding):
    source = "R-HSA-9960763. Match E2F4 1/(U T) association and 0.5/T release for both steps."


pair, ready, chain, two, four, assembled, site, bound = (
    cell.stock(nucleus, name, U) for name in (
        "e2f5_dp1", "gmnc_dimer_e2f5_dp1", "tap73_chain", "tap73_dimer", "tap73_tetramer",
        "gmnc_e2f5_dp1_tap73", "tap73_promoter", "tap73_promoter_gmnc_e2f5_tap73",
    )
)
message, inactive, engaged = (cell.stock(cytosol, name, U)
                              for name in ("tap73_mrna", "inactive_tap73_mrna", "tap73_ribosomes"))
parts: tuple[Component, ...] = (
    P73Assembly(chain=chain, pair=two, tetramer=four),
    GmncFeedback(scaffold=dimer, partner=pair, assembled=ready).named("gmnc_e2f5_capture"),
    GmncFeedback(scaffold=ready, partner=four, assembled=assembled).named("gmnc_tap73_capture"),
    *(RemodelerAccess(pool=s).named("tap73_access_" + s.key.replace(".", "_"))
      for s in (dimer, ready, assembled, chain)),
    AirwayDock(free=assembled, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("tap73_dock"),
    AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=message).named("tap73_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("tap73_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_tap73"),
    degradation(chain, 0.1 / T, source="Borrow 10 T free lifetime from FOXJ1."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pair, ready, chain, two, four, assembled, bound, message, inactive, engaged)
}
start[site] = 0.001 * U

# R-HSA-9960744. doi:10.1038/cdd.2017.178 Fig 1e reports a
# Mcidas/E2F4-responsive TAp73 promoter. Use this input for initiation
# before any tetramer is available. Assume an exclusive effective
# promoter shared with GMNC-E2F5 feedback. Occupancy holds the existing
# multicilin assembly away from DEUP1. No duplicate transcript budget.
mcidas_bound = cell.stock(nucleus, "tap73_promoter_mcidas_e2f4_dp1", U)
start[mcidas_bound] = 0 * U
parts += (
    AirwayDock(free=multicilin, vacant=site, bound=mcidas_bound, opened=ac.opened,
               closed=ac.closed).named("mcidas_tap73_dock"),
    AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=mcidas_bound, message=message).named("mcidas_tap73_output"),
    RemodelerAccess(pool=site).named("tap73_promoter_access"),
)
