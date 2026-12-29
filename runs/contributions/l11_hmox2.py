"""Follow an optional HMOX2 pulse with matched cytosolic heme.

Compare BLVRA product and HRI signal. Two iron atoms make one labile
load. Include heme in iron totals and count two biliverdins and two
CO per published extent. Pairing is solely a unit conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_blvra import biliverdin
from runs.contributions.l03_gower import heme
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_ferritin import iron
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemeRecovery(Component):
    source = (
        "P30519 RHEA:21764, PMID 7890772 recombinant human HO-2 "
        "accepts electrons from NADPH-cytochrome P450 reductase. "
        "Use ferrous heme b and three two-electron POR reductions per "
        "heme, each supplied by one NADPH. Assume rapid POR cycling in "
        "a competent ER unit and buffer water and H+. Share heme under "
        "l03_portland. Set unit-input flux at one heme/T to match "
        "BLVRA, linear in first encounters with oxygen and reductant."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    pigment: Stock = reads_amount(U)
    load: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * enzyme * substrate * gas * reduced / 2,
        per_cycle=[move(2, substrate, pigment), spend(6, gas), move(6, reduced, oxidized),
                   form(1, load), form(2, co)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_por_supported_hmox2", U)
co = cell.stock(cytosol, "carbon_monoxide", U)
route = HemeRecovery(enzyme=active, substrate=heme, gas=oxygen, reduced=nadph, oxidized=nadp,
                     pigment=biliverdin, load=iron, co=co)
supply = synthesis(active, 0 * U / T, source="Optional mature enzyme pulse.")
loss = degradation(active, 0.05 / T, source="Assume 20 T residence without mapping hepatocyte hours.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, co: 0 * U}
