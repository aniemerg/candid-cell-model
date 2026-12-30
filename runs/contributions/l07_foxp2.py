"""O15409. PMC2989892 reports direct repression of SRPX2 by human
FOXP2 isoform 1, with an 80.2% reporter decrease. Borrow that
fraction as a provisional maximum at full occupancy of an effective
site. It is neither an endogenous occupancy estimate nor a rate.
PMID 24179158 supports secretion in a neuronal context. Assume
permissive folding and glycan maturation and a shared extracellular
HGF pool as in l10_srpx2. No direct change to MET kinetics.

Compare available FOXP2 binding units with a 0.001 U promoter
weight and matched HGF. Count one factor per occupied promoter.
Follow each nascent chain through Sec61 and COPII to extracellular
free or HGF-bound SRPX2. Return channel and coat and release one
signal fragment. Reduced ligand retention can increase MET access.
Exclude independently supplied SRPX2 in this comparison.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_serpine1 as route, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l10_srpx2 import srpx2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SrpxSite(PromoterBinding):
    source = "Assume AFP open-dependent 1/(U T) binding and 2 T residence."


class SrpxOutput(Component):
    source = "Borrow MNT Pol II partition and rapid export. Use residual reporter activity when bound."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    residual = parameter(0.198, within=(0, 1))
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * (vacant + residual * occupied)
                   / (actb + aldh2 + 1 * U), publish_total=True)


factor, vacant, bound = (
    cell.stock(nucleus, key, U) for key in ("foxp2_units", "srpx2_promoter", "srpx2_foxp2")
)
stocks = tuple(cell.stock(cytosol, "srpx2_" + key, U) for key in (
    "mrna", "inactive_mrna", "ribosomes", "targeted", "sec61", "signal", "er", "copii", "outbound", "golgi",
))
message, inactive, engaged, cargo, occupied, signal, processed, loaded, outbound, golgi = stocks
# Borrow SERPINE1 secretory timing throughout without cargo-specific kinetic data.
parts: tuple[Component, ...] = (
    SrpxSite(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    SrpxOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               vacant=vacant, occupied=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("srpx2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_srpx2"),
    route.PaiTransit(cargo=cargo, channel=route.er.site, occupied=occupied, enzyme=route.er.active,
                     processed=processed, signal=signal).named("srpx2_transit"),
    route.Budding(cargo=processed, capacity=route.free, loaded=loaded,
                  outbound=outbound, arrived=golgi).named("srpx2_export"),
    route.PaiDelivery(source_pool=golgi, outside=srpx2).named("srpx2_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, vacant, bound, *stocks)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=factor).named("bl_l07_foxp2_factor_access"),
)
