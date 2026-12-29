"""MYLK2 activation of MEF2C during skeletal differentiation.

PMID 21556048 reports Thr80 phosphorylation and increased myogenic
conversion with MyoD in mouse cells. Transfer to an optional human
chromatinized MYOG locus. Model the phosphorylation-dependent
increment only. Assume a rapidly shuttling fraction of the active
CaM-bound kinase, one eligible chain per MEF2 unit and permissive
coregulators. No nuclear pool is supplied independently.

Compare CHRND transcription and MYLPF marking across active kinase
inputs. Count one ATP-derived phosphate in each activated, bound and
dual MEF2 unit. Both contacts retain the primed locus and only the
dual contact holds a MyoD dimer. Reuse MYOG message and translation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l01_mylk2 import active, atp_c, adp_c
from runs.contributions.l01_six4 import ac, tx, myod, primed, MyogenicSite, MyogenicOutput, message
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Thr80(FascinMark):
    source = "Assume one transfer per T at unit ATP, active kinase and substrate as for MYLPF."


class MefFootprint(MyogenicSite):
    source = (
        "Assume MEF2 followed by MyoD on primed MYOG. Borrow SIX4 "
        "1/(U T) binding and 2 T residence, with equal output per "
        "productive locus and no Thr80 reset during this pulse."
    )


free, marked, bound, dual = states = tuple(cell.stock(nucleus, label, U) for label in (
    "competent_mef2c", "mef2c_pt80", "myog_h33_mef2c_pt80", "myog_h33_mef2c_pt80_myod",
))
parts: tuple[Component, ...] = (
    Thr80(kinase=active, free=free, marked=marked, atp=atp_c, adp=adp_c),
    MefFootprint(free=marked, vacant=primed, bound=bound,
                 opened=ac.opened, closed=ac.closed).named("myog_mef2c"),
    MefFootprint(free=myod, vacant=bound, bound=dual,
                 opened=ac.opened, closed=ac.closed).named("myog_mef2c_myod"),
    Access(pool=bound).named("myog_mef2c_access"),
    MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=dual, message=message).named("mef2c_myog_tx"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
