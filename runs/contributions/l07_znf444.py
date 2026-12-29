"""Q8N0Y2. Endothelial ZNF444-dependent supply of surface SCARF1.

PMID 11978792, human endothelial promoter assays, distinguishes
SP1 binding from increased reporter response with EZF-2. Resolve
only the ZNF444-responsive share as effective occupancy, with SP1
permissive. Select the full-length membrane form, rapid processing,
ER insertion at translation completion and permissive glycosylation
(PMID 22279061). Exclude soluble transcripts from receptor accounting.

Compare early Ac-LDL uptake by SCARF1 versus MSR1 at matched tracer
and COPII input as available ZNF444 varies. Each occupied carrier
withholds one coat slot. Count one receptor chain in every loaded,
outbound, Golgi, surface, adhesion and ligand-bound state. Assume the
same stable post-delivery receptor cohort as l11_scarf1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l11_copii as coat, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l11_scarf1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EzfContact(PromoterBinding):
    source = "Assume accessible locus binding at 1/(U T) and 2 T residence for a stable ZNF444 pulse."


class ScarfTemplate(MNTTemplate):
    source = "Borrow the 0.001 U promoter weight of NOS3 and assume rapid transcript export."


factor, site, bound = tuple(cell.stock(nucleus, key, U) for key in (
    "free_znf444", "scarf1_promoter", "scarf1_znf444",
))
message, inactive, busy, er, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, "scarf1_" + key, U)
    for key in ("message", "inactive", "ribosomes", "er", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    EzfContact(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    ScarfTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("scarf1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=er).named("translate_scarf1"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("scarf1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=receptor).named("scarf1_surface_arrival"),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in (*states, factor, bound)}, site: 0.001 * U}
