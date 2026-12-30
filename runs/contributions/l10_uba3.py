"""UBA3-NAE1 thioester loading from recycled mature NEDD8.

Q8TBC4 PMID 9694792. One ATP becomes AMP and PPi per modifier.
Treat total active E1 as including occupied sites. The initial 1 U
is fully loaded in l09_ube2m. Both E2 transfers spend donor and thus
expose an empty site without requiring independent E1 return fluxes.
Use initial total >= loaded and protect assembled E1 during a short
pulse. Compare UBE2M and UBE2F loading after the initial charge is
spent at equal free UBA3 with varying free NAE1. Each total site
holds one chain of each, including when occupied. Ignore second
adenylate binding. Count free plus E1-bound modifier and downstream
conjugates including losses for the NEDD8 balance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs import expression_sources
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_senp8 import mature
from runs.contributions.l09_ube2m import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class E1Assembly(Component):
    source = (
        "Q13564 PMID 12740388 purified human APPBP1-UBA3 heterodimer. "
        "Assume stable 1:1 association on a 1 T scale at unit partners, "
        "with no direct complex supply or monomer catalysis."
    )
    regulator: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * regulator * catalytic,
                     per_cycle=[spend(1, regulator), spend(1, catalytic), form(1, enzyme)],
                     publish_extent=True)


class Nedd8Activation(Component):
    source = (
        "PMID 12740388 human Ubc12 transthiolation apparent Km "
        "103 µM ATP and 0.95 µM NEDD8. Borrow as occupancy proxies "
        "at assumed 100 µM/U ATP and 1 µM/U modifier. Assume "
        "maximum 1/T per unoccupied site, matching the E2 transfer "
        "timescale. Ignore back reaction with PPi."
    )
    total: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activate = cycle(
        rate=turnover * downhill.of(total, loaded) * free / (0.95 * U + free) * atp / (1.03 * U + atp),
        per_cycle=[spend(1, atp), spend(1, free), form(1, loaded), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nae1_uba3_total", U)
nae1 = cell.stock(cytosol, "available_nae1", U)
uba3 = cell.stock(cytosol, "available_uba3", U)
reaction = Nedd8Activation(total=active, loaded=donor, free=mature, atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    reaction,
    E1Assembly(regulator=nae1, catalytic=uba3, enzyme=active),
    *(part for subunit, name in ((nae1, "nae1"), (uba3, "uba3")) for part in (
        Access(pool=subunit).named(name + "_assembly_access"),
        synthesis(subunit, 0 * U / T, source="Optional free subunit cohort only."),
        degradation(subunit, 0.1 / T, source="Assume free chain lifetime 10 T."),
    )),
)
start: dict[Stock, Quantity] = {active: 1 * U, nae1: 0 * U, uba3: 0 * U}


# NAE1 (UniProt Q13564, GO:0019781) supplies the cytosol pool read by E1Assembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "NAE1", nae1, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
