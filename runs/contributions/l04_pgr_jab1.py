"""PMID 10722692. Mammalian interaction assays and pull-downs
support JAB1 binding to PR and SRC-1 and stabilization of their
association. Represent this as an additional occupied state that
must lose JAB1 before PR releases SRC-1. Order and copy counts are
assumptions. Supply nuclear ligand-bound PGR dimers only for a
receptor-positive pulse. Use available nuclear JAB1 as a binding
partner outside the assembled cytosolic COP9 deneddylase.

Compare equal receptor inputs with and without JAB1 for SRC-1
available to ESR1 and its associated H3 acetylation. Count one
PGR dimer and one NCOA1 in both complexes, one JAB1 in the trimer.
Only free NCOA1 undergoes existing turnover. No new catalytic route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_ncoa1 as src
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ProgesteroneAssembly(CapPartner):
    source = "Borrow ESR1:SRC-1 encounter of 1/(U T) and 2 T residence for both contacts."
    # Use the same borrowed scale for the stabilizing contact.


receptor, jab1, pair, trimer = (
    cell.stock(nucleus, key, U) for key in (
        "liganded_pgr_dimer", "available_nuclear_jab1", "pgr_ncoa1", "pgr_ncoa1_jab1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("pgr_ncoa1_access"),
    ProgesteroneAssembly(cap=receptor, partner=src.free, occupied=pair,
                         association=1 / (U * T)).named("pgr_src1"),
    ProgesteroneAssembly(cap=pair, partner=jab1, occupied=trimer,
                         association=1 / (U * T)).named("pgr_jab1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, jab1, pair, trimer)}
