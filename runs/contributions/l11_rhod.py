"""Limit the existing DIAPH2 activation request by a finite RhoD pulse.

Compare ACTB incorporation and later VPS8 delivery at equal DIAPH2
message. Include paused cargo in early beta1 totals and count a bound
GTP with active RhoD. No second formin activation reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_vps8 import early
from runs.contributions.l12_diaph2 import inactive, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalPause(Component):
    source = (
        "O00212 RHEA:19669, doi:10.1038/ncb935 RhoD/hDia2C-dependent "
        "alignment and reduced endosome motility, permissive Src assumed. "
        "Borrow l12_diaph2 isoform proxy and match its full subunit "
        "demand at 1 U RhoD-GTP. Assume RhoD lifetime equal to dimer "
        "lifetime with implicit GAP and buffered water. Represent reduced "
        "motility by transient exclusion of a beta1 cohort from VPS8, "
        "matching its initial 0.5/T hazard at unit formin and filament. "
        "Assume 2 T mean pause and 2/T shared cargo access."
    )
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    subunits: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    hydrolysis = parameter(0.2 / T, nonnegative=True)
    activation = parameter(0.8 / (U * T), nonnegative=True)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    gate = share(subunits, capacity=activation * loaded * subunits, grant=proportional)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    reset = cycle(rate=hydrolysis * loaded, per_cycle=[move(1, loaded, resting), form(1, pi)])
    pause = flow(source=mobile, target=held, rate=capture * dimer * actin * mobile, publish_total=True)
    resume = flow(source=held, target=mobile, rate=release * held)


loaded, resting, held = (
    cell.stock(cytosol, name, U) for name in
    ("endosomal_rhod_gtp", "rhod_gdp", "actin_paused_endosomal_beta1")
)
parts: tuple[Component, ...] = (
    EndosomalPause(loaded=loaded, resting=resting, pi=phosphate_c, subunits=inactive,
                   dimer=active, actin=filament, mobile=early, held=held),
    # l02_rhod_whamm also draws on active RhoD, so the pool is allocated.
    Access(pool=loaded).named("endosomal_rhod_gtp_access"),
)
# Initially match the previously assumed sustained signal.
start: dict[Stock, Quantity] = {loaded: 1 * U, resting: 0 * U, held: 0 * U}
