"""PMIDs 10958686 and 18045992. Human HDAC4 associates with
14-3-3 and PP2A-B55 regulates nuclear import. Resolve YWHAB as
one eligible binding unit on the tracked cytosolic SIK1 product.
Assume bound HDAC4 waits for dissociation before dephosphorylation.
Use S246 as the single effective retained phosphate on this branch,
without attributing all import control to this residue. Other sites
including S298 unresolved. Buffer water and nuclear transport.
Use the existing soluble B55 holoenzyme as B55 alpha proxy.

At matched SIK1 input vary phosphorylated RNA adaptor occupancy
for free YWHAB and HDAC4 returned to SLC2A4 repression. Count
one YWHAB and one phosphorylated scaffold in held. One Pi per
return to the unmodified state, none from binding or transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l04_phax import pp2a
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_sik1 import excluded, scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HdacReturn(Component):
    source = "Borrow 1 T SIK1 unit reaction time and SIK3 2 T recovery delay."
    phospho: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    remove = cycle(rate=hydrolysis * enzyme * phospho,
                   per_cycle=[move(1, phospho, plain), form(1, phosphate)], publish_extent=True)
    enter = flow(source=plain, target=nuclear, rate=transit * plain)


held = cell.stock(cytosol, "ywhab_hdac4_ps246", U)
plain = cell.stock(cytosol, "hdac4_ready_for_reentry", U)
parts: tuple[Component, ...] = (
    Access(pool=excluded).named("hdac4_ps246_access"),
    # Match the RNA adaptor 1 T unit capture and 2 T residence.
    AdaptorProtection(available=ywhab, substrate=excluded, protected=held).named("ywhab_hdac4"),
    HdacReturn(phospho=excluded, enzyme=pp2a, plain=plain, phosphate=phosphate_c, nuclear=scaffold),
)
start: dict[Stock, Quantity] = {held: 0 * U, plain: 0 * U}
