"""CREBBP binds nuclear FOXO1 and keeps it off its promoter.

Reactome R-HSA-9626928 (release 99, nucleoplasm): CREBBP binds FOXO1.
Daitoku et al. 2004 (PNAS 101:10042, PMID 15220471), mouse Foxo1 in
cultured cells: CBP binds and acetylates Foxo1 at K242, K245 and
K262, a modification involved in attenuating Foxo1 as a
transcription factor, and Sir2 binds and reverses it. Tinkum et al.
2013 (J Biol Chem 288:27999, PMID 23918930), fasted mice: FOXO1, not
p53, drives the robust p21 induction and sits on the endogenous
promoter. No affinity, occupancy or rate is taken from either.

First FOXO1 stock. The cell had FOXO3 and FOXO4 forms only, and
l07_foxo3_cdkn1a let FOXO3 stand for the family on CDKN1A. This file
declares nuclear available FOXO1 as an optional input, zero supply
by default because its amount in this cell is unknown, with
first-order loss of the free form. Both belong here and nowhere else.

Model. Free FOXO1 takes the shared conditional CDKN1A slot with the
FOXO3 site and output classes and adds to the existing p21 message.
CREBBP, the 1 U nuclear pool of runs.acetylation that histone
writing, CREB1, MITF, CITED4, GLI3 and the thyroid receptors use,
pairs reversibly with free FOXO1. The pair has no promoter contact.
Acetylation and SIRT1 reversal (R-HSA-9626945, R-HSA-9617758) are
separate events and are not done here.

What limits. FOXO1 is the scarce partner at low input, so the pair
grows with FOXO1 and cuts its CDKN1A occupancy roughly in half at
1 U free CREBBP and matched residence. At high FOXO1 the CREBBP pool
becomes limiting: histone acetylation by CREBBP and every other
CREBBP contact see less of it. Sum available_foxo1 + foxo1_crebbp +
cdkn1a_foxo1 for FOXO1 and add foxo1_crebbp to CREBBP totals.

Assumed. A 1:1 pair with the 1/(U T) contact and 2 T residence of
other nuclear contacts. Treating the CREBBP-bound form as wholly
off the promoter is an upper bound on the measured attenuation,
which the abstract assigns to the acetylated product. The 0.5 T
promoter residence and template weight are those FOXO3 uses. A 10 T
lifetime for free FOXO1. Cytosolic FOXO1, AKT phosphorylation and
14-3-3 export are not represented: unknown, not zero. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l07_foxo3_cdkn1a import FoxoOutput, FoxoSite
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FoxoCbpPairing(NucleosomeContact):
    source = (
        "R-HSA-9626928; PMID 15220471: CBP binds Foxo1. Assume a 1:1 "
        "pair, 1/(U T) contact and 2 T residence. No measured affinity."
    )


class Foxo1Site(FoxoSite):
    source = (
        "PMID 23918930: FOXO1 on the endogenous p21 promoter in fasted "
        "liver. Borrow the open-dependent 1/(U T) binding and 0.5 T "
        "residence l07_foxo3_cdkn1a assumes for FOXO3."
    )


class Foxo1Output(FoxoOutput):
    source = "PMID 23918930 for direction. One mature CDKN1A RNA per allocated completion, as for FOXO3."


foxo1, pair, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_foxo1", "foxo1_crebbp", "cdkn1a_foxo1",
))
parts: tuple[Component, ...] = (
    synthesis(foxo1, 0 * U / T, source=(
        "Optional nuclear FOXO1 input. Zero by default: its amount here is "
        "unknown. Absorbs translation, import and the fasting signal.")),
    degradation(foxo1, 0.1 / T, source="Assume a 10 T lifetime of free FOXO1, as for free FOXO3 partners."),
    FoxoCbpPairing(reader=crebbp, free=foxo1, bound=pair).named("l04_foxo1_crebbp_pairing"),
    Foxo1Site(free=foxo1, vacant=p.vacant, bound=occupied, opened=ac.opened, closed=ac.closed,
              release=2 / T).named("l04_cdkn1a_foxo1_contact"),
    Foxo1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=p.message).named("l04_cdkn1a_foxo1_output"),
    # Pairing, promoter contact and loss all draw free FOXO1, owned here.
    # CREBBP and the vacant slot keep their policies in l07_k18 and l07_taf3_reader.
    RemodelerAccess(pool=foxo1).named("l04_available_foxo1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
