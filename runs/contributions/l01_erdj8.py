"""Allocate ER PE during growth of cargo-bearing phagophores.

Under a shared cargo pulse, compare ER PE remaining for PIGG and PE
delivered before sealing. Lipid input augments the existing patch supply.
This is an amount proxy, without conversion to vesicle diameters.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l09_phagophore import cargo, lipid
from runs.contributions.l12_pigg import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GrowthWindow(Component):
    source = (
        "R03 Q9Y2G8 rows 770063 and 770065, PMID 32492081: ERdj8 "
        "modulates autophagosome growth in mammalian cells. Assume ERdj8 "
        "increases effective time for lipid import per unsealed cargo patch. "
        "PMID 34074213 supports ER phospholipid scrambling. Assume rapid "
        "scrambling exposes luminal donor PE to an implicit ATG2 route. "
        "DNAJC16 regulates access, without directly transporting lipid."
    )
    regulator: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    # Match PIGG's 0.5 U/T initial lipid demand at unit inputs. Allow
    # proportional allocation above their combined reference demand.
    influx = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(er, capacity=ceiling * er, grant=proportional)
    expand = flow(
        source=er, target=patch, rate=influx * regulator * growing * er, publish_total=True,
    )


active = cell.stock(cytosol, "er_dnajc16", U)
growth = GrowthWindow(regulator=active, growing=cargo, er=donor, patch=lipid)
supply = synthesis(active, 0.1 * U / T, source="Effective ER delivery balancing loss at a unit pool.")
loss = degradation(active, 0.1 / T, source="Borrow illustrative PIGG complex lifetime of 10 T.")
parts: tuple[Component, ...] = (growth, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
