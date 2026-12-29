"""A2RRP1, PMID 32616520. Human NBAS interacts with UPF1 at
the ER near translocons. Follow a supplied ER-associated post-
termination substrate already eligible for surveillance. Cytosol
includes the cytosolic ER face here. Exclude lumenal material.
Model one NBAS recruitment site per UPF1 and assume release upon
SMG1C docking. No new phosphorylation or decay branch. Only the
supplied RNA uses this route. Other NBAS trafficking uses unresolved.

Compare equal ER and soluble qualifying RNA with 0 and 0.5 U NBAS.
Follow soluble UPF1 availability and SMG6 commitment. Include the
tethered state in both NBAS and UPF1 totals and shared docked state
once in RNA, UPF1 and SMG1C balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_smg1 as nmd
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ErHandoff(Component):
    source = "Borrow SMG1C unit recruitment in 1 T and assume 2 T UPF1 residence before escape."
    tethered: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    transfer = cycle(
        rate=nmd.surveillance.association * tethered * message * kinase,
        per_cycle=[move(1, message, docked), spend(1, tethered), spend(1, kinase), form(1, scaffold)],
        publish_extent=True,
    )


nbas = cell.stock(cytosol, "er_face_nbas", U)
bound = cell.stock(cytosol, "er_nbas_upf1", U)
message = cell.stock(cytosol, "er_qualifying_host_rna", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=nbas, partner=nmd.upf1, occupied=bound,
               association=1 / (U * T)).named("nbas_upf1_binding"),
    Access(pool=bound).named("nbas_upf1_access"),
    ErHandoff(tethered=bound, scaffold=nbas, message=message, kinase=nmd.active, docked=nmd.docked),
)
start: dict[Stock, Quantity] = {nbas: 0 * U, bound: 0 * U, message: 0 * U}
