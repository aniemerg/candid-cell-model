"""Two SIN3B forms compete for an effective chromatin-bound MYT1 unit.

Q01538, PMID 15935060. Interaction and co-IP support MYT1
association with long and short Sin3B isoforms, with HDAC recruitment
by the long form. Select the available HDAC1-bearing SIN3B as long
form proxy. Pool short SF293 and SF302 in a separate closed cohort
lacking the HDAC-binding region. Their competition is hypothetical.

Vary short form at fixed nuclear MYT1 docking units and K4me2 docks.
Compare long-form allocation between MYT1, ING and MXI1 and pooled
K27 erasure. Retain the same K27 activity as ING recruitment. No
specific PLP1 transcript or local residue response inferred. Include
both occupied states in the MYT1 pulse and only long-bound in the
HDAC1 balance. Return one acetate per hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_sin3b as s
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus, acetylated, unmarked


class MytContact(NucleosomeContact):
    source = "PMID 15935060. Match MXI1 capture 1/(U T) and 2 T mean residence for either form."


myt1, short, inactive, active = states = tuple(cell.stock(nucleus, k, U) for k in (
    "chromatin_myt1", "short_sin3b_units", "myt1_short_sin3b", "myt1_sin3b_hdac1",
))
start: dict[Stock, Quantity] = {x: 0 * U for x in states}
parts: tuple[Component, ...] = (
    MytContact(reader=short, free=myt1, bound=inactive).named("myt1_short_contact"),
    MytContact(reader=s.free, free=myt1, bound=active).named("myt1_long_contact"),
    RemodelerAccess(pool=myt1).named("myt1_access"),
    s.Sin3bErasure(catalyst=active, substrate=acetylated, available=unmarked,
                   product=s.acetate).named("myt1_sin3b_erase"),
)
