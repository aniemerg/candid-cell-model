"""P17542. PMC207591 reports murine P4.2 transactivation by
TAL1:E47 with GATA1, LMO2 and LDB1. PMC2700898 reports TAL1 and
LSD1 co-occupancy during repression. Transfer to an optional human
nucleated erythroblast interval. Lump two elements into one site
with the GATA1-LMO2-LDB1 complement permissive. Choose the existing
RCOR1-HDAC2-LSD1 complex and preserve its K4 activity. Assume
corepressor occupancy blocks transcription, without asserting which
mark causes repression. No new HDAC reaction assigned.

Compare available TAL1 at fixed E47 and 0.001 U site weight. Each
occupied site holds one heterodimer and each repressed site also
holds one CoREST unit. Follow EPB42 delivery to ANK1 and SLC4A1.
Assume rapid RNA export and membrane association, one protein 4.2
per completed chain. Carry protein into the subsequent erythrocyte
interval. No transcription in mature red cells.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_lsd1 as lsd, transcription as tx, translation as tr
from runs.contributions.l01_epb42 import free
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_e47 import chain
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TalContact(NucleosomeContact):
    source = "Borrow E47 1/(U T) and 2 T residence for pairing and subsequent CoREST recruitment."


class EpbSite(PromoterBinding):
    source = "Assume KLF1-ALAD open-dependent binding and 2 T residence."


class EpbOutput(MNTTemplate):
    source = "Assume one EPB42 message per productive completion as for erythroid ALAD."


tal1, pair, vacant, bound, silent = (
    cell.stock(nucleus, key, U) for key in
    ("free_tal1", "tal1_e47", "epb42_permissive", "epb42_tal1", "epb42_tal1_corest")
)
message, inactive, engaged = (
    cell.stock(cytosol, "epb42_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
parts: tuple[Component, ...] = (
    TalContact(reader=tal1, free=chain, bound=pair).named("tal1_e47_pair"),
    RemodelerAccess(pool=pair).named("tal1_e47_access"),
    EpbSite(free=pair, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=bound).named("epb42_bound_access"),
    TalContact(reader=lsd.corest, free=bound, bound=silent).named("epb42_corest"),
    lsd.K4Oxidation(active=silent, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
                    carbon=lsd.released, oxidant=lsd.peroxide).named("epb42_corest_k4"),
    EpbOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("epb42_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_epb42"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (tal1, pair, vacant, bound, silent, message, inactive, engaged)
}
