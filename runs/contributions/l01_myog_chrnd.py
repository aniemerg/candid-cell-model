"""Myogenin-dependent delta subunit supply for both endplate forms.

P15173. PMID 11350961 supports myogenin binding at the delta promoter
in vitro, PMID 11024014 examines myogenic factor occupancy in mouse
muscle. Transfer a permissive low-activity state to human CHRND using
the existing MYOG–E47 heterodimer. Resolve its contribution only.

At equal preformed dimer and MIR206 weight compare transcript allocation
and fetal versus adult assembly as CHRND availability varies. Count the
occupied site toward MYOG and E47. Count one delta per precursor, free
chain, alpha-delta pair and each pentamer across channel states.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_chrnd import delta
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_myogenin import pair, MyogenicOutput, MyogenicSite
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class DeltaSite(MyogenicSite):
    source = (
        "Borrow MIR206 unit encounter and 2 T promoter residence. "
        "Assume one effective E-box and 0.001 U background Pol II "
        "weight. Ignore other myogenic factors for this increment."
    )


class DeltaMaturation(Component):
    source = (
        "Lump membrane insertion, folding and arrival at the available "
        "delta pool over 1 T, matching unit alpha-delta assembly time."
    )
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    fold = flow(source=precursor, target=ready, rate=rate * precursor)


site = cell.stock(nucleus, "chrnd_promoter", U)
bound = cell.stock(nucleus, "chrnd_myogenin_e47", U)
message, inactive, engaged, precursor = (cell.stock(cytosol, name, U) for name in
    ("chrnd_mrna", "inactive_chrnd_mrna", "chrnd_ribosomes", "nascent_chrnd"))
parts: tuple[Component, ...] = (
    DeltaSite(free=pair, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    # This promoter is claimed by the bare heterodimer here and by the
    # CSRP3-bound one in l12b_csrp3_myf6, with no allocation policy between
    # them. Add the one policy here, in the owner's file.
    RemodelerAccess(pool=site).named("chrnd_promoter_access"),
    MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=message).named("chrnd_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("chrnd_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_chrnd"),
    DeltaMaturation(precursor=precursor, ready=delta),
)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
