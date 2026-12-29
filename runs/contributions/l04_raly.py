"""PMID 32080181, mouse liver promoter occupancy and NF-Y
interaction. Borrow positive regulation of SREBF2 for a supplied
human hepatic promoter weight (suggest 0.001 U like PCSK9).
Assume NF-Y first and one RALY per active promoter. Only the
coactivated increment is resolved. Use background Pol II allocation,
rapid export and ER insertion, with subsequent SCAP-dependent
transport and processing owned by INSIG and SREBP modules.

Compare PCSK9 expression and SCAP left for SREBF1 at matched
NF-Y with varying RALY. One trimer on primed or active promoter,
one RALY on active only. Each translated precursor recruits one
SCAP retained until Golgi cleavage. Assume fast carrier return.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_srebf1 as lipids, translation as tr, transcription as tx
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_insig1 import er2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Srebf2Message(MNTTemplate):
    source = "Borrow PCSK9 productive share from the 1 U background."


raly, site, primed, active = (cell.stock(nucleus, name, U) for name in (
    "available_raly", "srebf2_promoter", "srebf2_nfy", "srebf2_nfy_raly",
))
message, inactive, busy, chain = (cell.stock(cytosol, name, U) for name in (
    "srebf2_mrna", "srebf2_inactive_mrna", "srebf2_ribosomes", "er_srebf2_precursor",
))
parts: tuple[Component, ...] = (
    # Assume 1 T capture at unit factor and 2 T residence per contact.
    CapPartner(cap=site, partner=trimer, occupied=primed, association=1 / (U * T)).named("srebf2_nfy"),
    CapPartner(cap=primed, partner=raly, occupied=active, association=1 / (U * T)).named("srebf2_raly"),
    Access(pool=primed).named("srebf2_nfy_access"),
    Srebf2Message(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("srebf2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_srebf2"),
    Access(pool=lipids.scap).named("scap_cargo_access"),
    lipids.ScapLoading(chain=chain, carrier=lipids.scap, paired=er2).named("srebf2_loading"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (raly, site, primed, active, message, inactive, busy, chain)}
