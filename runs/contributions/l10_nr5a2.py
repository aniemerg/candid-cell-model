"""Hepatic LRH-1 availability modulates the existing CYP7A1 supply.

With a fixed NR5A2 cohort compare hydroxylation versus sulfation after
PIAS1 transfer. Soluble and sequestered receptor sum to the supplied
amount. Each sequestered receptor retains one SUMO1 until editing.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow
from runs.contributions import l10_sult2b1 as sterols
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_pias1 import pias1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class HepaticResponse(Component):
    source = (
        "Reactome R-HSA-4755494 selects PIAS1 as one E3. PMID 15923626 "
        "supports reversible exclusion of SUMO-modified LRH-1 from active "
        "chromatin in PML bodies. Assume excess PML and lump tag removal "
        "by buffered isopeptidases at l09_arf's 0.5/T rate. PMID 15205472 "
        "supports human LRH-1 stimulation of CYP7A1 transcription. Assume "
        "other cofactors permissive, fast expression, and an inducible "
        "increment at most equal to basal delivery with 1 U midpoint."
    )
    soluble: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    transfer = parameter(1 / (U * U * T), nonnegative=True)  # l10_pias1
    editing = parameter(0.5 / T, nonnegative=True)
    store = cycle(rate=transfer * ligase * soluble * donor,
                  per_cycle=[move(1, soluble, reserve), move(1, donor, spent)],
                  publish_extent=True)
    mobilize = cycle(rate=editing * reserve,
                     per_cycle=[move(1, reserve, soluble), form(1, sumo)])
    induce = control(target=delivery,
                     replace=delivery.baseline * (1 + soluble / (soluble + 1 * U)))


lrh1 = cell.stock(nucleus, "accessible_nr5a2", U)
reserve = cell.stock(nucleus, "pml_sumo1_nr5a2", U)
supply = next(part for part in sterols.parts
              if isinstance(part, Synthesis) and part.protein.key == sterols.cyp7a1.key)
response = HepaticResponse(soluble=lrh1, reserve=reserve, ligase=pias1, donor=charged,
                           spent=free, sumo=released, delivery=supply.produce)
parts: tuple[Component, ...] = (response,)
start: dict[Stock, Quantity] = {lrh1: 0 * U, reserve: 0 * U}
