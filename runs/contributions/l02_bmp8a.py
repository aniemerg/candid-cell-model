"""PMID 28465413, mouse spermatogonia. Transfer the reported
dual SMAD response to an optional corresponding human cohort.
Select ACVR2A from the alternatives for each arm. No assignment
of ligand selectivity, tissue outcome or mixed type I assemblies.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_gdf7 import BmpAssembly, GdfSevenSignal, free, two, smad1, smad1_p
from runs.contributions.l09_spsb1 import resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import smad2, dual, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpEightCapture(BmpAssembly):
    source = (
        "Borrow BMP2 sequential type I assembly with 2 T residence "
        "and one type II pair per mature dimer. Assume equal encounters "
        "and two ATP for priming either pair of type I kinases."
    )


class BmpEightSignal(GdfSevenSignal):
    source = (
        "Match GDF7 effective transfer 1/(U² T) for both arms. "
        "Retain the tetramer through two marks per SMAD."
    )


ligand = cell.stock(cytosol, "external_bmp8a_dimer", U)
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("bmp8a_route"),
    Access(pool=resting).named("alk5_bmp8a_access"),
)
start: dict[Stock, Quantity] = {ligand: 0 * U}
for label, chain, substrate, product in (
    ("alk3", free, smad1, smad1_p), ("alk5", resting, smad2, dual),
):
    prefix = "bmp8a_" + label + "_"
    single, double, poised, active = states = tuple(
        cell.stock(cytosol, prefix + state, U) for state in ("single", "double", "poised", "active")
    )
    start.update({s: 0 * U for s in states})
    parts += (
        BmpEightCapture(ligand=ligand, chain=chain, second=two, single=single, double=double,
                        poised=poised, active=active, donor=atp_c, spent=adp_c).named(prefix + "assembly"),
        *(Access(pool=s).named(prefix + str(i)) for i, s in enumerate(states[:3])),
        BmpEightSignal(receptor=active, substrate=substrate, product=product,
                       donor=atp_c, spent=adp_c).named(prefix + "signal"),
    )
# Vary ALK3 and compare SMAD2 marking at fixed resting ALK5.
# One ligand per state, two type I chains after single and one
# ActRIIA pair per poised or active tetramer, across both arms.
