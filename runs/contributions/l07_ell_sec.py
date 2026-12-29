"""An ELL-associated pause can recruit the shared CDK9 supply.

P55199 PMID 22252557 supports early ELL recruitment before AFF4
and an ELL contribution to pause release at rapidly induced genes.
Focus on release only. Select a permissive early response cohort
with one AFF4 accessory set including AF9 and EAF cofactors. Test
T2b compatibility as a P-TEFb substitution, not an assignment of
endogenous SEC cyclin preference. No increase in total polymerase
or kinase. The T2b supply remains the short-pulse l07_cdk9 pool.

Vary ELL with equal AFF4 and 7SK input. Compare Integrator access,
T2b sequestration and ACTB precursor output. Count one paused Pol II
and ELL per intermediate, one accessory set and kinase only in SEC.
Capture removes Pol II from ordinary release. Each successful escape
returns all three factors, charges one ATP and leaves one effective
pause-factor phosphate implicit with productive entry as in INTAC.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class EllContact(BAF45Binding):
    source = "Assume 1/(U T) capture and 2 T dwell as for TFIID contacts."


class SecRelease(Component):
    source = (
        "Borrow 1/T recruitment at unit partners, 2 T escape and "
        "INTAC 1 U ATP midpoint. Assume 1/T maximum per assembled "
        "kinase as in other nuclear CDK transfers, no fitted gain."
    )
    early: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ell: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    load = cycle(rate=on * early * scaffold * kinase,
                 per_cycle=[move(1, early, assembled), spend(1, scaffold), spend(1, kinase)])
    unload = cycle(rate=off * assembled,
                   per_cycle=[move(1, assembled, early), form(1, scaffold), form(1, kinase)])
    resume = cycle(rate=turnover * assembled * atp / (1 * U + atp),
                   per_cycle=[move(1, assembled, productive), form(1, scaffold), form(1, kinase),
                              form(1, ell), move(1, atp, adp)], publish_extent=True)


ell, early, aff, sec = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nuclear_ell", "paused_pol_ii_ell", "aff4_accessory_sets", "paused_pol_ii_ell_aff4_t2b",
))
parts: tuple[Component, ...] = (
    EllContact(scaffold=ac.paused, partner=ell, assembled=early),
    SecRelease(early=early, scaffold=aff, kinase=ac.active_t2b, assembled=sec,
               ell=ell, productive=ac.productive, atp=atp_c, adp=adp_c),
    *(RemodelerAccess(pool=s).named(f"ell_sec_access_{i}") for i, s in enumerate((early, sec, ac.active_t2b))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
