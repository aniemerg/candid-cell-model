"""R-HSA-9614787 and PMID 18634568. Optional Schwann cell cohort.

Compare SEC61 and signal peptidase availability across EGR2 pulses
at fixed SOX10 and 0.001 U accessible MPZ weight. Supply this site
only in the myelinating state. Count SOX10 in both occupied states,
EGR2 in dual. Each insertion returns one channel and ribosome and
cleavage releases one signal fragment. Stop before Golgi maturation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_sox10 import free
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active
from runs.contributions.l06_secretory import LuminalTransit, site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MpzSite(PromoterBinding):
    source = "R-HSA-9614787. Borrow CDH19 SOX10 1/(U T) capture and 2 T residence."


class MpzEnhancer(SkaPairing):
    source = (
        "Assume SOX10 then EGR2 on a composite intronic element with "
        "SMARCA4 permissive. Model induced increment only. Match SOX10 "
        "rates. Borrow CDH19 rapid export, SEC61 1 T insertion and "
        "signal cleavage 1/T at saturation. No liver scaling."
    )


vacant, bound, dual = (cell.stock(nucleus, key, U) for key in
    ("mpz_site", "mpz_sox10", "mpz_sox10_egr2"))
message, inactive, busy, new, product, signal = (cell.stock(cytosol, "mpz_" + key, U)
    for key in ("mrna", "inactive_mrna", "sec61_80s", "er_new", "er_cleaved", "er_signal"))
parts: tuple[Component, ...] = (
    MpzSite(free=free, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    MpzEnhancer(first=bound, second=egr2, pair=dual),
    Access(pool=bound).named("mpz_sox10_access"),
    Access(pool=egr2).named("nuclear_egr2_access"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=dual, message=message).named("mpz_tx"),
    tr.MessageDecay(message=message, inactive=inactive).named("mpz_decay"),
    LuminalTransit(template=message, channel=site, ribosome=tr.free, complex_=busy, lumen=new).named("mpz_entry"),
    CadherinSignalRemoval(enzyme=active, chain=new, product=product, signal=signal).named("mpz_cleavage"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, dual, message, inactive, busy, new, product, signal)
}
