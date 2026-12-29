"""Q5VIR6. PMID 19620288 supports mammalian GARP tethering
and interaction with VAMP4, STX6 and STX16. Use membrane GARP
already supplied by l09_vps52 via l11_arl5b. Assume AP1-uncoated
VAMP4 becomes available for return after endosome transit. One
VAMP4 equivalent per modeled carrier. Keep receptor traffic separate.
Compare TGN VAMP4 available to AP1 and GARP available to BLTP3B.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ap5 import ready
from runs.contributions.l09_ap1_uncoat import vamp
from runs.contributions.l09_ap1_vamp4 import snare
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_arl5b import membrane
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Vamp4Return(Component):
    source = (
        "Pool outbound transit and return budding over an assumed "
        "2 T. Borrow 1 T unit-input GARP capture and pairing as "
        "in l11_arfrp1. Count ready as target SNARE capacity. "
        "Borrow l11_cog single pooled ATP reset by NSF with "
        "phosphate, water and alpha-SNAP implicit."
    )
    outbound: Stock = reads_amount(U)
    inbound: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    nsf: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    route = flow(source=outbound, target=inbound, rate=transit * outbound)
    capture = cycle(rate=binding * inbound * garp,
                    per_cycle=[move(1, inbound, held), spend(1, garp)])
    fuse = cycle(rate=pairing * held * ready,
                 per_cycle=[move(1, held, cis), spend(1, ready), form(1, garp)])
    reset = cycle(rate=activity * cis * nsf * atp,
                  per_cycle=[move(1, cis, returned), form(1, ready), move(1, atp, adp)],
                  publish_extent=True)


inbound, held, cis = (cell.stock(cytosol, name, U) for name in (
    "returning_vamp4", "vps53_garp_vamp4_carrier", "tgn_retrieval_cis_vamp4",
))
parts: tuple[Component, ...] = (
    Vamp4Return(outbound=vamp, inbound=inbound, garp=membrane, held=held, ready=ready,
                cis=cis, returned=snare, nsf=nsf, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (inbound, held, cis)}
