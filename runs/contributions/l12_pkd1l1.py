"""PMIDs 24336289 and 24336288. Use PKD1L1 with PKD2L1 in
primary cilia. Ciliary calcium changes can leave bulk calcium nearly
unchanged. Borrow the direction of SMO-dependent GLI2 tip accumulation
and GLI1 output in mouse fibroblasts, without fitting the 24 h result.
Treat GLI2 promoter access as an effective human activation route.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l01_gli3 import GliMessage, GliPromoter, message, site
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l12_gpr161 import smo, occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TipResponse(Component):
    source = (
        "Supply open heteromers as functional units without imposing "
        "subunit multiplicity. Borrow l11_pkd1l3 inward permeability "
        "at fixed drive. Keep entered calcium local for a short pulse. "
        "Assume up to twofold acceleration of SMO-driven tip recruitment "
        "with 1 U calcium midpoint. Lump subsequent activator maturation "
        "and nuclear arrival into one T. Neglect export during induction."
    )
    channel: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    free_smo: Stock = reads_amount(U)
    bound_smo: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(0.5 / (U * T), nonnegative=True)
    gain = parameter(1, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=external, target=local, rate=permeability * channel * external,
                 publish_total=True)
    _signal = (free_smo + bound_smo) * (1 + gain * local / (1 * U + local))
    position = flow(source=mobile, target=tip, rate=recruit * mobile * _signal)
    activate = flow(source=tip, target=nuclear, rate=transit * tip)


class Gli2Binding(GliPromoter):
    source = (
        "Assume GLI2 competes with GLI3 for one accessible promoter, "
        "with permissive coactivators and the GLI3 1/(U T) on and "
        "0.5/T off rates. Use the same Pol II weight for either state."
    )


channel = cell.stock(cilium, "open_pkd1l1_pkd2l1", U)
local = cell.stock(cilium, "primary_cilium_calcium_increment", U)
mobile = cell.stock(cytosol, "recruitable_gli2", U)
tip = cell.stock(cilium, "tip_gli2", U)
nuclear = cell.stock(nucleus, "active_gli2", U)
bound = cell.stock(nucleus, "gli1_promoter_gli2", U)
parts: tuple[Component, ...] = (
    TipResponse(channel=channel, external=bath, local=local, free_smo=smo, bound_smo=occupied,
                mobile=mobile, tip=tip, nuclear=nuclear),
    Access(pool=site).named("gli1_promoter_access"),
    Gli2Binding(activator=nuclear, site=site, occupied=bound),
    GliMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("gli2_driven_gli1"),
)
# At equal SMO compare GLI1 translation with different channel pulses.
# Include both activator-bound sites in promoter totals and local entry
# in the external calcium balance. One translation and decay owner.
start: dict[Stock, Quantity] = {s: 0 * U for s in (channel, local, mobile, tip, nuclear, bound)}
