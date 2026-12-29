"""Q9UKY1. Limit productive NF-Y availability through ZHX1 binding.

PMIDs 10441475 and 12237128 support NF-Y interaction and ZHX1
repression. Assume one ZHX1 dimer per intact soluble NF-Y trimer,
and test the limiting case of an inactive complex until dissociation.
No direct assignment of a ZHX1 DNA target or induced NF-Y degradation.
In particular binding alone does not establish CCNB2 repression.

At equal nuclear NF-Y and MYBL2 vary available ZHX1 and follow
CCNB2-MuvB assembly and cyclin B2 translation. Count two ZHX1 and
one each of NF-YA, B and C per mixed complex. Include both unbound
and promoter-held trimers in NF-Y balances.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ZhxPair(GmncDimer):
    source = "Assume 1/(U T) pairing and 2 T residence for a closed ZHX1 pulse."


class NfyContact(BAF45Binding):
    source = "Borrow CCNB2 1/(U T) encounter and 0.5/T release to isolate partner availability."


chain, pair, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_zhx1", "zhx1_dimer", "zhx1_nfy_trimer",
))
parts: tuple[Component, ...] = (
    ZhxPair(chain=chain, pair=pair),
    NfyContact(scaffold=trimer, partner=pair, assembled=held),
    RemodelerAccess(pool=pair).named("zhx1_pair_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
