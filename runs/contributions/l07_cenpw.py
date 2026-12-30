"""Q5EE01. Exchange CENP-W between nucleolar NPM1 and CENP-T.

PMID 22002061 reports B23 association and CENP-W stabilization in
human cells. Assume shuttling untagged NPM1 protects one W chain
per chaperone equivalent during interphase and competes with RPS9.
CENP-T captures released W as a histone-fold pair (PMC8245036).
No direct handoff or obligatory nucleolar transit assumed.

With fixed total W compare early free W loss and later CENP-M capture
at two NPM1 supplies. Count W once in free, protected, TW, reserved
and occupied forms through presentation and direct NDC80 loading.
Only the chaperoned form retains NPM1. Keep T stable over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l05_nmd3 import npm1
from runs.contributions.l05_rps9 import Rps9Protection
from runs.contributions.l07_cenph import tw
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class WProtection(Rps9Protection):
    source = "Borrow RPS9 protection kinetics, 1/(U T) capture and 1 T residence."


class TwPair(BAF45Binding):
    source = "Assume H/K-like 1/(U T) pairing with tenfold slower loss at 0.05/T for stable T/W."


w, t, protected = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_cenpw", "free_cenpt", "npm1_cenpw",
))
parts: tuple[Component, ...] = (
    WProtection(free=w, chaperone=npm1, held=protected),
    TwPair(scaffold=t, partner=w, assembled=tw, release=0.05 / T),
    RemodelerAccess(pool=w).named("cenpw_free_access"),
    RemodelerAccess(pool=tw).named("cenptw_pair_access"),
    synthesis(w, 0 * U / T, source="Optional delivery of free CENP-W."),
    degradation(w, 0.1 / T, source="Assume 10 T free lifetime, half the TW dwell."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# CENPW (UniProt Q5EE01, GO:0000775) supplies the nucleus pool read by TwPair.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CENPW", w, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
