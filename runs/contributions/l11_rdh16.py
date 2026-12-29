"""Microsomal RDH16 competes with LRAT for the existing holo-RBP1 pulse.

Compare retinyl ester and RDH11 substrate supply with oxidation off.
Include retained aldehyde in both carrier and retinoid balances. Only
release returns apo-RBP1 and free all-trans-retinal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import apo, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HoloRetinolOxidation(Component):
    source = (
        "O75452 RHEA:48488. PMID 12534290 human RoDH-4 recognizes "
        "holo-CRBP. PMID 9677409 recombinant microsomes, UniProt Km "
        "0.13 micromolar NAD+ and 5.8 micromolar all-trans-retinol. "
        "Avoid assigning free alcohol affinity to bound retinol. Use "
        "illustrative 1 U midpoint for each input and 1/T turnover "
        "at saturation. Assume cytosolic NAD+ access at ER, buffered "
        "protons and 2 T retinal residence as for retinol. LRAT "
        "already allocates holo-RBP1."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    retinal: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * alcohol / (alcohol + 1 * U) * nad / (nad + 1 * U),
                    per_cycle=[move(1, alcohol, aldehyde), move(1, nad, nadh)], publish_extent=True)
    unload = cycle(rate=release * aldehyde,
                   per_cycle=[move(1, aldehyde, retinal), form(1, apo)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_rdh16", U)
aldehyde = cell.stock(cytosol, "retinal_rbp1", U)
route = HoloRetinolOxidation(enzyme=enzyme, alcohol=bound, aldehyde=aldehyde, apo=apo,
                             retinal=retinal, nad=nad, nadh=nadh)
supply = synthesis(enzyme, 0 * U / T, source="Optional microsomal RDH16 pulse.")
loss = degradation(enzyme, 0.05 / T, source="Borrow RDH11 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, aldehyde: 0 * U}
