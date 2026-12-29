"""O75364. PITX3 can relieve SMRT repression of NR4A2 at SLC6A3.

PMID 19144721 supports reduced Nurr1-SMRT association in a mouse
midbrain neuron context. Transfer to one human DAT regulatory unit
as a hypothesis. Assume net exchange of SMRT-HDAC3 for PITX3 with
NR4A2 retained. The relieved site has ordinary NR4A2 productivity,
without a second activation bonus. Keep shared K27 activity of bound
HDAC3 as at RARB2. No DAT-specific acetylation state is inferred.

At matched NR4A2 and active SMRT compare PITX3 input for delivery of
DAT to the RIT2 surface pathway. Include both new states in promoter
and NR4A2 balances. Only silent carries phospho-HDAC3, while relieved
withholds PITX3 until dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_nr4a2 as dat, l07_pp4 as pp, transcription as tx
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class NurrMask(BAF45Binding):
    source = "Borrow RARB2 SMRT contact scale 1/(U T) and 2 T residence."


class PitxExchange(Component):
    source = "Assume stable PITX3 pulse with effective exchange matching SMRT capture and release."
    silent: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    relieved: Stock = reads_amount(U)
    ordinary: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    replace = cycle(rate=k * silent * factor,
                    per_cycle=[move(1, silent, relieved), spend(1, factor), form(1, enzyme)])
    leave = cycle(rate=off * relieved, per_cycle=[move(1, relieved, ordinary), form(1, factor)])
    erase = flow(source=marked, target=plain, rate=pp.pulse.activity * silent * marked, publish_total=True)


factor, silent, relieved = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_pitx3", "slc6a3_nr4a2_smrt_hdac3", "slc6a3_nr4a2_pitx3",
))
parts: tuple[Component, ...] = (
    NurrMask(scaffold=dat.bound, partner=pp.hdac3_p, assembled=silent),
    PitxExchange(silent=silent, factor=factor, relieved=relieved, ordinary=dat.bound,
                 enzyme=pp.hdac3_p, marked=acetylated, plain=unmarked),
    dat.DatOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=relieved, message=dat.message).named("pitx3_dat_output"),
    RemodelerAccess(pool=dat.bound).named("dat_nr4a2_access"),
    RemodelerAccess(pool=silent).named("dat_smrt_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
