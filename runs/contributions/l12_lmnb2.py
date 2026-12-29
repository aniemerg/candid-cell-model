"""PMID 42781858, smooth muscle cell reconstitution. Transfer
farnesylation-dependent B2 rim localization and B1 dependence
of normal network organization. Do not assign a mixed dimer.
Select the fully processed subpopulation as for l12_lmnb1.

At matched FPP and SAM compare B1 dimer appearance and organized
B2 incorporation across B2 inputs. Both dimer pools retain two
C15 groups and methyl esters per unit. One terminal fragment
leaves per cleaved chain. The organizing B1 cohort is retained.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l12_lmnb1 import (
    LaminPrenylation, LaminCleavage, LaminAssembly, icmt, ft, rce1, dimer,
)
from runs.nuclear_inventory import cell, nucleus


class Meshwork(Component):
    source = (
        "Borrow B1 processing and homodimer scales. Assume 1/T "
        "organization at unit B1 and no exchange over this pulse. "
        "Rim counts include disorganized and organized dimers."
    )
    scaffold: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    network: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    order = flow(source=peripheral, target=network, rate=rate * scaffold * peripheral, publish_total=True)


precursor, lipidated, cleaved, ester, fragment, rim, organized = states = tuple(
    cell.stock(nucleus, "lmnb2_" + key, U) for key in
    ("precursor", "farnesylated", "cleaved", "methyl_ester", "tripeptide", "rim_dimers", "organized_dimers")
)
parts: tuple[Component, ...] = (
    LaminPrenylation(enzyme=ft.active, precursor=precursor, lipid=ft.fpp,
                     mature=lipidated, ppi=ft.ppi).named("lmnb2_farnesylation"),
    LaminCleavage(enzyme=rce1, lipidated=lipidated, cleaved=cleaved, fragment=fragment).named("lmnb2_cut"),
    icmt.TerminalEsterification(enzyme=icmt.active, acceptor=cleaved, ester=ester,
                                donor=icmt.sam, spent=icmt.sah).named("lmnb2_esterification"),
    LaminAssembly(chain=ester, dimer=rim).named("lmnb2_pair"),
    Meshwork(scaffold=dimer, peripheral=rim, network=organized),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
