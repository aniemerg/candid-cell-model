"""Q9Y5W3. Conditional endothelial KLF2 to NOS3 to cytosolic NO.

PMC2211816, cultured human endothelial cells and promoter assays,
supports KLF2-dependent NOS3 expression. Model the inducible fraction
only. PMID 23965989 supports BH4-dependent human eNOS coupling. Count
one cofactor per chain before pairing as an effective assembly order,
without asserting a free holo monomer intermediate is required.

At matched calcium and KLF2 compare available BH4 and subsequent
CYGB flux as SPR supply varies. Count bound BH4 once per committed
chain and twice per active dimer. Release before chain degradation.
For every two NO count two arginine to citrulline, three NADPH to
NADP and four oxygen consumed. Retain both cofactors in coupled turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l11_nos1 as nos, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_spr import bh4
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class EndothelialSynthase(nos.NeuronalSynthase):
    source = (
        "P29474 RHEA:19897. Borrow NOS1 CaM midpoint 1 U and coupled "
        "turnover 0.5/(U³ T) for cytosol-facing eNOS. Assume rapid membrane "
        "targeting, heme, flavins and CaM available. Water and H+ buffered."
    )


class PterinCapture(BAF45Binding):
    source = "Assume reversible BH4 commitment at 1/(U T) and 0.5/T. Ignore uncoupled activity."


class NosPair(GmncDimer):
    source = "Assume 1/(U T) pairing, mean 10 T before disassembly on NOS1 turnover scale."


factor, site, bound = tuple(cell.stock(nucleus, key, U) for key in (
    "endothelial_klf2", "nos3_vacant", "nos3_klf2",
))
message, inactive, busy, chain, loaded, active = states = tuple(cell.stock(cytosol, "nos3_" + key, U)
    for key in ("message", "inactive", "ribosomes", "chain", "bh4_chain", "coupled_dimer"))
parts: tuple[Component, ...] = (
    PromoterBinding(free=factor, vacant=site, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("klf2_nos3"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("nos3_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("nos3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_nos3"),
    degradation(chain, 0.1 / T, source="Assume NOS1 lifetime for free NOS3 chains only."),
    PterinCapture(scaffold=chain, partner=bh4, assembled=loaded),
    NosPair(chain=loaded, pair=active, off=0.1 / T),
    EndothelialSynthase(enzyme=active, ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline,
                        reduced=nos.nadph, oxidized=nos.nadp, o2=nos.oxygen, product=nos.nitric_oxide),
    *(RemodelerAccess(pool=s).named(f"nos3_access_{i}") for i, s in enumerate((chain, loaded, bh4))),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in (*states, factor, bound)}, site: 0.001 * U}
