"""Q9HBW0. At matched external LPA and surface LPAR2 vary apical
NHERF2 and compare PIP2 cleavage, shared active Gq and the NHERF2
left for NHE3 clustering. Occupied LPAR2 recruits one NHERF2 to its
C-terminal PDZ ligand. The scaffolded receptor still loads Gq and
adds a receptor-local PLC-beta route. Each occupied, Gq-coupled or
scaffolded unit is one receptor and one LPA. Scaffolded units also
hold one NHERF2, returned on release. Gq branch only. The Gi and
G12/13 branches of LPAR2 are left out, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_bdkrb2 import dag, ip3, pip2, plc
from runs.contributions.l09_lpar6 import lpa
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_nherf2 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LpaTwoCapture(NeurokininBCapture):
    source = (
        "PMID 9525886 (An 1998, cloned human receptor in transfected "
        "cells) LPA response of LPAR2. No binding or exchange rate is "
        "taken from it. Borrowed TACR3 1/(U T) association, 1/T "
        "escape and 1/T exchange at unit nucleotide, with a GDP-"
        "retaining Gq encounter before exchange. Closed receptor "
        "pulse without turnover. External LPA is the l09_lpar6 "
        "stock, shared with LPAR6 and the outer lipases."
    )


class ScaffoldHold(TransContact):
    source = (
        "PMID 15143197 (Oh 2004, transfected cultured cells) NHERF2 "
        "binds the LPAR2 C terminus through a PDZ domain. No affinity "
        "is taken from it. Assumed: capture of occupied receptor "
        "only, 1/(U T) and 2 T residence from the borrowed contact "
        "class, and LPA leaves only after the scaffold lets go."
    )


class ScaffoldedSignal(Component):
    source = (
        "PMID 15143197 NHERF2 also binds PLC-beta3, and raising or "
        "silencing NHERF2 raises or lowers LPA-driven PLC-beta "
        "activity. Reported as inositol phosphate and calcium "
        "responses, not as rates. Assumed: the scaffolded receptor "
        "loads Gq in one lumped step at the borrowed 1/(U U T) "
        "exchange scale, and the shared surface PLC-beta cohort gains "
        "a local route that needs both scaffold and active Gq, each "
        "with a 1 U half-response, at the borrowed l05_bdkrb2 "
        "1/(U T) cleavage scale. PLC-beta3 is not resolved from that "
        "cohort and is retained through every cleavage."
    )
    scaffold: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    exchange = cycle(rate=activation * scaffold * idle * donor,
                     per_cycle=[move(1, idle, loaded), move(1, donor, displaced)],
                     publish_extent=True)
    cleave = cycle(rate=cleavage * enzyme * lipid * scaffold / (half + scaffold)
                   * loaded / (half + loaded),
                   per_cycle=[spend(1, lipid), form(1, backbone), form(1, head)],
                   publish_extent=True)


# Owned here: the LPAR2 receptor states. LPA, Gq, guanine nucleotides,
# PIP2 and its products, PLC-beta and NHERF2 keep their owners and their
# policies (l11_plpp2 share on LPA, gq_access, apical_nherf2_access).
surface, bound, coupled, scaffolded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_lpar2", "lpa_lpar2", "lpa_lpar2_gnaq_gdp", "lpa_lpar2_nherf2",
))
parts: tuple[Component, ...] = (
    LpaTwoCapture(ligand=lpa, receptor=surface, bound=bound, ternary=coupled, inactive=resting,
                  engaged=active, donor=gtp, displaced=gdp).named("l06_lpar2_lpa_gq_capture"),
    ScaffoldHold(receptor=adaptor, sites=bound, occupied=scaffolded).named("l06_lpar2_nherf2_hold"),
    ScaffoldedSignal(scaffold=scaffolded, idle=resting, loaded=active, donor=gtp, displaced=gdp,
                     enzyme=plc, lipid=pip2, backbone=dag, head=ip3).named("l06_lpar2_scaffolded_signal"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
