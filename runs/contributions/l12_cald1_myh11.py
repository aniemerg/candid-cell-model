"""R-HSA-445704. PMID 2941015 reports relief of caldesmon inhibition
without complete caldesmon dissociation in a tropomyosin-containing
actomyosin ATPase assay. Select protected ACTA2 sites, borrowing
dense 1:7 occupancy from PMID 2947901. Follow MYH11 ATP turnover
at matched phospho-head input across available repaired CaM.

Count seven ACTA2 positions and one CALD1 in each patch. Permissive
and cycling also hold one CaM and four calcium ions. Cycling retains
one modified head. Assume only one head at a time per patch and omit
latch formation during this short occupied interval.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_acta2_motor import track, modified, atp_c, adp_c, phosphate_c, reaction
from runs.contributions.l12_cald1_actin import Patch, CaldesmonContact, plain, repaired, calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PermissiveMotor(Component):
    source = (
        "Borrow ACTG2 head encounter and ATP-dependent detachment "
        "1/(U T) per permissive patch and attached head respectively. "
        "Only unattached patches release CaM."
    )
    available: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    cycling: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    attach = cycle(rate=reaction.capture * head * available,
                   per_cycle=[move(1, available, cycling), spend(1, head)])
    release = cycle(rate=reaction.turnover * cycling * atp,
                    per_cycle=[move(1, cycling, available), form(1, head), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


blocked, permissive, cycling = states = tuple(
    cell.stock(cytosol, "cald1_seven_acta2_" + name, U)
    for name in ("blocked", "cam_ca4", "cam_ca4_myh11")
)
parts: tuple[Component, ...] = (
    Access(pool=track).named("contractile_acta2_access"),
    Access(pool=blocked).named("acta2_cald1_access"),
    Access(pool=permissive).named("acta2_cald1_cam_access"),
    Patch(actin=track, protein=plain, complex_=blocked).named("acta2_cald1_patch"),
    CaldesmonContact(client=blocked, cam=repaired, ca=calcium, bound=permissive).named("acta2_cald1_cam"),
    PermissiveMotor(available=permissive, head=modified, cycling=cycling, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
