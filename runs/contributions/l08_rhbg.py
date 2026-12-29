"""Illustrative epithelial basolateral transport of an amine tracer.

Q9H310 and PMID 15284342, human RhBG expressed in Xenopus oocytes.
Apparent methylammonium Km 2.6 mM, ammonium inhibition Ki about 3 mM.
Use 1 mM/U for both in a common basolateral bath. Treat external
ammonium as a competitor only. The tracer starts protonated, distinct
from the neutral external l08_rhag stock. Set RHAG amount and supply
to zero for this epithelial comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l08_rhag import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasolateralAmine(Component):
    source = (
        "Use apparent competitive inhibition and net inward flux over "
        "a short initial gradient. One neutral base reaches cytosol "
        "with one proton equivalent left in the external buffer. This "
        "electroneutral accounting does not resolve the permeant species. "
        "Assume maximum 1 U/T per U accessible surface sites."
    )
    sites: Stock = reads_amount(U)
    tracer: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    km = parameter(2.6 * U, within=(0.001, 1000))
    ki = parameter(3 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    entry = flow(source=tracer, target=inside,
                 rate=activity * sites * tracer / (tracer + km * (ki + competitor) / ki),
                 publish_total=True)


sites = cell.stock(cytosol, "basolateral_rhbg_sites", U)
tracer = cell.stock(cytosol, "basolateral_methylammonium", U)
route = BasolateralAmine(sites=sites, tracer=tracer, competitor=ammonium, inside=free)
supply = synthesis(sites, 0 * U / T, source="Conditional surface expression only.")
loss = degradation(sites, 0.1 / T, source="Borrow illustrative RHAG surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Vary external ammonium at matched tracer. Follow remaining lysosomal
# acid and sum tracer, free, neutral outside and trapped equivalents.
start: dict[Stock, Quantity] = {sites: 0 * U, tracer: 0 * U}
