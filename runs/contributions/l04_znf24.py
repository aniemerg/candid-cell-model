"""PMC3557646 human promoter binding and MCF7 expression support
ZNF24 repression of VEGFA. PMC3967971 tracks tagged VEGF165 trafficking
in COS7 and human endothelial cells. Assume a permissive VEGFA165
producer with up to 0.001 U promoter weight within background Pol II.
Assume full repression per occupied site. Fold RNA processing and
export into message production and ER targeting into translation.

Compare 0 and 1 U ZNF24 at equal promoter weight for COPII available
to PDGF and extracellular ligand accessible to VEGFR2. Follow the
soluble release cohort only. Count one site free or blocked and two
chains per disulfide-linked homodimer through secretion and receptor
binding. Redox and glycosylation substrates buffered. Cytosol-indexed
secretory stages and illustrative transit rates as in l02_pdgfa.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l10_esm1 as surface, l11_copii as coat, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class VegfaPair(Component):
    source = "UniProt P15692. Assume PDGF-like unordered association of identical ER chains."
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=0.5 * association * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])


free, site, blocked = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in ("free_znf24", "vegfa_site", "vegfa_znf24")
)
message, inactive, busy, chain, er, loaded, outbound, golgi = route = tuple(
    cell.stock(cytosol, "vegfa165_" + name, U)
    for name in ("message", "inactive", "busy", "er_chain", "er_dimer", "loaded", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    # Borrow 1 T capture at unit input and 2 T dwell from PromoterBinding.
    PromoterBinding(free=free, vacant=site, bound=blocked, opened=ac.opened, closed=ac.closed).named("znf24_site"),
    # ZNF24 here and the AP-2alpha dimer in l07_tfap2a_vegfa draw on the same free site.
    Access(pool=site).named("vegfa_site_access"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=site, message=message).named("vegfa_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("vegfa_loss"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("vegfa_chain"),
    VegfaPair(chain=chain, dimer=er),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("vegfa_bud"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface.vegf).named("vegfa_secrete"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in nuclear + route}
