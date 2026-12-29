"""R-HSA-77592. Select intronless H1-0 as in l04_h10_export.
Use one CstF trimer here, distinct from hexameric FOS CPA.
Assume CBC binds the capped precursor and remains through packaging.
Each cut frees CF I, CF II and CstF, leaving CPSF, PAPOLA and a
PABPN1 complement on the upstream end. Borrow the FOS 250 A target,
pooling priming with extension. Keep CPSF and CBC through export
docking. Compare H1-0 pulses for trimer diversion, FOS processing
and TAP occupancy. One downstream fragment per cut enters XRN2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_fos_cpsf3 as fos, l04_cstf as cstf, l04_h10_export as cargo
from runs.contributions.l04_xrn2 import ProcessiveClearance, xrn2
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class IntronlessCleavage(Component):
    source = (
        "Assume sequential recruitment at 1 T per stage at unit partners "
        "except 0.1 U CF II. Match FOS 1 T cleavage and two addition "
        "stages totaling 2 T at unit ATP. Water and metal buffered."
    )
    precursor: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    cpsf: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    cfim: Stock = reads_amount(U)
    cfii: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    packaged: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    recruit = parameter(10 / (U * U * U * T), nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    extension = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * precursor * cbc * cpsf,
                 per_cycle=[move(1, precursor, early), spend(1, cbc), spend(1, cpsf)])
    join = cycle(rate=recruit * early * trimer * cfim * cfii,
                 per_cycle=[move(1, early, partial), spend(1, trimer), spend(1, cfim), spend(1, cfii)])
    load = cycle(rate=capture * partial * pap * coat,
                 per_cycle=[move(1, partial, assembled), spend(1, pap), spend(1, coat)])
    cleave = cycle(rate=activity * assembled,
                   per_cycle=[move(1, assembled, cut), form(1, fragment),
                              form(1, trimer), form(1, cfim), form(1, cfii)], publish_extent=True)
    tail = cycle(rate=extension * cut * atp,
                 per_cycle=[move(1, cut, packaged), form(1, pap), form(1, coat),
                            spend(250, atp), form(250, ppi)], publish_extent=True)


states = tuple(cell.stock(nucleus, "h1_0_" + key, U) for key in (
    "precursor", "cbc_cpsf_precursor", "partial", "assembled", "cleaved",
    "downstream", "xrn2_bound", "digested",
))
precursor, early, partial, assembled, cut, fragment, bound, digested = states
parts: tuple[Component, ...] = (
    Access(pool=cstf.trimer).named("cstf_trimer_access"),
    Access(pool=fos.processing.cfim).named("cfim_free_access"),
    IntronlessCleavage(precursor=precursor, cbc=fos.cap.free, cpsf=fos.processing.complete,
                       early=early, trimer=cstf.trimer, cfim=fos.processing.cfim, cfii=fos.dimer,
                       partial=partial, pap=fos.processing.papola, coat=fos.paxt.pabpn1,
                       assembled=assembled, cut=cut, fragment=fragment, atp=fos.energy.atp_c,
                       ppi=fos.products.ppi, packaged=cargo.packaged),
    ProcessiveClearance(free=xrn2, body=fragment, bound=bound, digested=digested).named("xrn2_h10"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
