"""P27448. Activate MARK3 at the shared LKB1 complex.

PMIDs 14976552 and 15084291 support activation-loop phosphorylation
of MARK family kinases. Treat l05_gamma1's LKB1:STRAD:MO25 as the
STRADA:CAB39 variant and one representative T-loop transfer as
sufficient. Assume inactive MARK3 contributes no catalytic flux and
ignore reset during the pulse. No total CAB39 to active set conversion.

Replace a direct active MARK3 input by equal latent material. Compare
gamma1 AMPK priming, CDC25C retention and MITF phosphorylation.
Docked counts once toward LKB1 complex and MARK3. Count one transferred
phosphate on activated MARK3 through its existing retirement route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_gamma1 import upstream, atp_c, adp_c
from runs.contributions.l05_mark3_mitf import enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MarkDock(TransContact):
    source = "Assume 1/(U T) kinase encounter and 2 T residence without transfer."


class MarkPriming(Component):
    source = (
        "Assume 2/T turnover per docked LKB1 complex and 1 U ATP "
        "midpoint, matching basal gamma1 priming at unit ATP. "
        "No AMP enhancement transferred to MARK3."
    )
    docked: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    activate = cycle(rate=turnover * docked * atp / (1 * U + atp),
                     per_cycle=[move(1, docked, active), form(1, upstream), move(1, atp, adp)],
                     publish_extent=True)


latent = cell.stock(cytosol, "unprimed_mark3", U)
held = cell.stock(cytosol, "lkb1_strada_cab39_mark3", U)
parts: tuple[Component, ...] = (
    MarkDock(receptor=upstream, sites=latent, occupied=held),
    MarkPriming(docked=held, upstream=upstream, active=enzyme, atp=atp_c, adp=adp_c),
    Access(pool=upstream).named("lkb1_complex_access"),
    Access(pool=latent).named("unprimed_mark3_access"),
    Access(pool=held).named("lkb1_mark3_access"),
    synthesis(latent, 0 * U / T, source="Conditional unprimed MARK3 supply."),
    degradation(latent, 0.05 / T, source="Match active MARK3 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {latent: 0 * U, held: 0 * U}
