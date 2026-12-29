"""Q03111. Acetylated H3 can recruit an ENL-bearing SEC cohort.

PMC5582839 human nuclear extracts and nucleosomal transcription
support SEC recruitment by H3K9ac. PMID 21873227 supports ENL/AF9
as alternative SEC components. Model only the histone-dependent
increment. Assign an AFF4/EAF complement without AF9 to this route
instead of increasing the preassembled AF9 input. Assume exchange
on the ELL-bearing paused cohort and retain T2b as in l07_ell_sec.

Compare ACTB precursor production and 7SK competition at equal ELL
with varying free ENL. Count one K9ac in reader, scaffold and final
SEC contacts, protected from erasure while held. After CDK9 spends
one ATP Pol II enters ordinary productive elongation. Return the
chromatin-associated scaffold for reuse without directly making RNA
or inferring ACTB-specific ENL recruitment.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_ell_sec as sec
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_ac
from runs.nuclear_inventory import cell, nucleus


class EnlContact(sec.EllContact):
    source = "Borrow the ELL 1/(U T) association and 2 T residence for chromatin and AFF4 contacts."


enl, reader, partners, tether, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_mllt1", "h3k9ac_mllt1", "aff4_eaf_before_mllt1",
    "h3k9ac_mllt1_aff4_eaf", "paused_pol_ii_ell_mllt1_k9ac_aff4_t2b",
))
parts: tuple[Component, ...] = (
    EnlContact(scaffold=k9_ac, partner=enl, assembled=reader).named("mllt1_k9ac"),
    EnlContact(scaffold=reader, partner=partners, assembled=tether).named("mllt1_aff4"),
    sec.SecRelease(early=sec.early, scaffold=tether, kinase=ac.active_t2b, assembled=held,
                   ell=sec.ell, productive=ac.productive, atp=sec.atp_c, adp=sec.adp_c).named("mllt1_sec"),
    *(RemodelerAccess(pool=s).named(f"mllt1_access_{i}") for i, s in enumerate((reader, tether, held))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
