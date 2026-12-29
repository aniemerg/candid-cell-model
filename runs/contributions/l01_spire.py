"""Illustrative redistribution of an added SPIRE2 cohort over 4 T.

Follow intact protein without synthesis or loss during the short comparison.
Cytosol includes the external face of internal vesicles. The added pool is
empty by default, leaving background abundance unknown.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class SpireExchange(Component):
    source = (
        "R03 Q8WWL2, GO:0030659 (ISS 577002-3). PMC5021521 reports "
        "Spir-2 and myosin V recruitment in the Rab11 vesicle system. "
        "Assume excess docking sites, with Rab11, motor and lipid effects "
        "pooled into reversible capture. No MYO6 binding is inferred."
    )
    soluble: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    # Assume a 1 T relaxation time and equal partition at equilibrium.
    capture = parameter(0.5 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    attach = flow(source=soluble, target=docked, rate=capture * soluble)
    detach = flow(source=docked, target=soluble, rate=departure * docked, publish_total=True)


class VesicleAssembly(Component):
    source = (
        "Q8WWL2 GO:0045010 (IEA 576985). DOI 10.1038/ncb2353: Spire1/2 "
        "and Formin-2 support actin tracks on mouse oocyte vesicles. Borrow "
        "local activation, assuming sufficient partners and immediate mixing "
        "of new tracks into accessible ACTB. Count subunits incorporated "
        "through coupled nucleation and growth. Avoid assigning an obligatory "
        "tetrameric seed from WH2 occupancy (DOI 10.1002/cm.21124)."
    )
    docked: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    # Assume the same effective throughput per active U as l01_arp.BranchGrowth.
    # Its monomer allocation applies here as well. Rates are synthetic.
    growth = parameter(0.5 / (U * T), nonnegative=True)
    incorporate = flow(
        source=monomer, target=polymer, rate=growth * docked * monomer, publish_total=True,
    )


free = cell.stock(cytosol, "spire2_soluble", U)
docked = cell.stock(cytosol, "spire2_vesicular", U)
exchange = SpireExchange(soluble=free, docked=docked)
assembly = VesicleAssembly(docked=docked, monomer=actb_protein, polymer=filament)
parts: tuple[Component, ...] = (exchange, assembly)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}
