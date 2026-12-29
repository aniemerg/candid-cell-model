"""Q99677 (LPAR4, P2Y9/GPR23). At matched external LPA vary surface
LPAR4 and compare active Gs with its freed beta-gamma, the shared
cyclase response downstream of it, and the LPA left for LPAR2, LPAR6
and the outer lipases. Occupied LPAR4 recruits the Gs trimer and
releases GTP-loaded Gs alpha and one beta-gamma per exchange, so the
second step that changes is Gs available to adenylyl cyclase. One LPA
and one receptor per occupied site, both returned on release. Count
one GTP exchanged for GDP per Gs activation.

Gs branch only. This is what sets LPAR4 apart from the Gq capture of
LPAR2 in this cell. Its reported calcium and G12/13 Rho branches are
left out, not set to zero. No receptor entry or arrestin step.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_lpar6 import lpa
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ucn2 import UrocortinResponse, beta2, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LpaFourResponse(UrocortinResponse):
    source = (
        "PMID 12724320 (Noguchi 2003, receptor expressed in cultured "
        "cells) specific LPA binding to p2y9/GPR23 with LPA-driven "
        "adenylyl cyclase stimulation and calcium mobilization. "
        "Recalled from that paper and not re-read here: a binding Kd "
        "near 45 nM. No rate is taken from it and U is not mapped to "
        "molar. Borrowed: 0.5/(U T) association and 2 T residence, "
        "a 1 U binding midpoint, and the ADRB1 unit Gs exchange scale "
        "per occupied receptor from the urocortin class. The receptor "
        "is retained through every exchange."
    )


# Owned here: surface LPAR4 and its LPA-occupied form. LPA, Gs and the
# guanine nucleotides keep their owners and their one policy each (the
# l11_plpp2 share on LPA, the ADRB1 and cyclase files for the rest).
# Only `leave` spends the occupied site, so it needs no policy.
surface = cell.stock(cytosol, "surface_lpar4", U)
occupied = cell.stock(cytosol, "lpa_lpar4", U)
parts: tuple[Component, ...] = (
    LpaFourResponse(receptor=surface, ligand=lpa, occupied=occupied, trimer=beta2.trimer,
                    alpha=beta2.active, pair=partner, donor=gtp, released=gdp).named("l06_lpar4_lpa_gs_exchange"),
    Access(pool=surface).named("l06_lpar4_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional surface LPAR4 input. No Translation makes it yet."),
    degradation(surface, 0.1 / T, source="Assume 10 T free surface lifetime. Occupied form protected."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, occupied: 0 * U}
