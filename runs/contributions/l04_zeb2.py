"""Conditional CDH1 promoter repression in the common Pol II pool.

O60315 GO:0001227. Mammalian promoter experiments (PMID 11430829)
support a requirement for both E2 boxes. Count a paired promoter as
one unit and one effective ZEB2 footprint across both sites. Do not
equate CDH1 transcription with cell state. Only accessible unoccupied
promoters support the modeled basal share. Borrow synthetic promoter
weight, dwell time and conditional factor supply from l04_nkx28.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_nkx28 as sites, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class PairedFootprint(sites.PromoterBinding):
    source = "O60315. Reversible occupancy of the composite CDH1 site."


class CadherinTranscription(Component):
    source = "PMID 11430829. Shared opening gates basal transcription as well as binding."
    vacant: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    produce = flow(
        source=external("implicit_nucleotides"), target=rna,
        rate=ac.elongation.turnover * productive * ac.recruitable.of(vacant, opened, closed)
        / (actb + aldh2 + 1 * U), publish_total=True,
    )


zeb2 = cell.stock(nucleus, "free_zeb2", U)
vacant = cell.stock(nucleus, "cdh1_paired_sites", U)
bound = cell.stock(nucleus, "cdh1_zeb2", U)
rna = cell.stock(nucleus, "cdh1_rna", U)
occupancy = PairedFootprint(free=zeb2, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed)
output = CadherinTranscription(
    vacant=vacant, opened=ac.opened, closed=ac.closed, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna,
)
parts: tuple[Component, ...] = (occupancy, output)
start: dict[Stock, Quantity] = {zeb2: 0 * U, vacant: 0.001 * U, bound: 0 * U, rna: 0 * U}
