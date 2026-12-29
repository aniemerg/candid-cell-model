"""PMC230548 and PMID 10995766. SPBP interaction with the human
stromelysin promoter supports an optional responsive MMP3 cohort.
Transfer promoter logic from fibroblast studies, assuming permissive
coactivators and at most 0.001 U site from background Pol II weight.
Count processing and export with message arrival, ER targeting and
signal removal with chain completion. Secretory transit as for PDGF.

Compare nuclear TCF20 pulses at fixed sites for shared ribosomes,
COPII and plasmin partition between proMMP1 and proMMP3. One site
per recruited factor and one proenzyme through each secretory stage.
Only intact extracellular precursor enters l06_prommp3. Existing
activation, catalytic action and retirement remain sole owners.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l11_copii as coat, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l06_prommp3 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


free, site, bound = nuclear = tuple(cell.stock(nucleus, k, U) for k in (
    "available_tcf20", "mmp3_spre", "mmp3_spre_tcf20",
))
message, inactive, busy, er, loaded, outbound, golgi = route = tuple(
    cell.stock(cytosol, "prommp3_" + k, U)
    for k in ("message", "inactive", "busy", "er", "loaded", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    # Assume AFP-like 1 T encounter and 2 T residence on accessible DNA.
    PromoterBinding(free=free, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("tcf20_spre"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("mmp3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("mmp3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=er).named("mmp3_chain"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("prommp3_bud"),
    coat.SurfaceDelivery(arrived=golgi, exposed=precursor).named("prommp3_secrete"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in nuclear + route}
