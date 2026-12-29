"""Activate ribitol phosphate for the shared dystroglycan linker.

A4D126 4180-1 and RHEA:12456. PMID 27194101 (human cell and
recombinant studies) supports ISPD production of CDP-ribitol for FKTN
and FKRP. PMC8192872 supports redundant SLC35A1/A4 delivery in HEK293
cells. Pool their stable Golgi capacity, assuming available counterions.
The existing 2 U Golgi preload can be withheld to expose new supply.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l12_sgpl1 import ctp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l03_dystroglycan import ribitol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RibitolSupply(Component):
    source = (
        "Assume one activation per ribitol phosphate, one PPi released. "
        "At 1 U CTP and enzyme, match activation and delivery at 1/T. "
        "Assume proportional access with headgroup activation up to 2 U/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    capacity = parameter(2 * U / T, nonnegative=True)
    allocation = share(donor, capacity=capacity, grant=proportional)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    activate = cycle(rate=efficiency * enzyme * substrate * donor,
                     per_cycle=[spend(1, substrate), spend(1, donor),
                                form(1, activated), form(1, released)])
    transport = flow(source=activated, target=lumen, rate=uptake * activated, publish_total=True)


enzyme = cell.stock(cytosol, "active_crppa", U)
substrate = cell.stock(cytosol, "ribitol_5_phosphate", U)
activated = cell.stock(cytosol, "cdp_ribitol", U)
route = RibitolSupply(enzyme=enzyme, substrate=substrate, donor=ctp, released=ppi,
                      activated=activated, lumen=ribitol)
supply = synthesis(enzyme, 0.05 * U / T, source="Assumed steady supply at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow l03_dystroglycan lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, substrate: 0 * U, activated: 0 * U}
