"""Use an optional ER potassium pulse with the noncardiac ER cohort.

At fixed potassium gradient compare Na/K pump exchange during TMCO1
release. Sum lumenal, cytosolic and external potassium including other
organelle transfers. Calcium gates without consumption. No voltage
feedback onto release or fixed counterion stoichiometry.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import potassium_in
from runs.contributions.l11_tmem64 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TricExchange(Component):
    source = (
        "Q9NVV0 RHEA:29463. PMID 20643059 purified TRIC-B bilayers "
        "support cytosolic Ca activation and lumenal Ca inhibition. "
        "Full 138 pS conductance in symmetric 210 mM K cannot set flux "
        "in U/T. Assume equal effective volumes, fixed zero voltage, "
        "independent 1 U Ca midpoints on each face and 1/T maximum "
        "exchange per unit channel as for TMCO1. Omit substates."
    )
    pore: Stock = reads_amount(U)
    cyt_ca: Stock = reads_amount(U)
    er_ca: Stock = reads_amount(U)
    cyt_k: Stock = reads_amount(U)
    er_k: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    _gate = cyt_ca / (1 * U + cyt_ca) / (1 + er_ca / (1 * U))
    fill = flow(source=cyt_k, target=er_k, rate=permeability * pore * _gate * cyt_k, publish_total=True)
    return_k = flow(source=er_k, target=cyt_k, rate=permeability * pore * _gate * er_k, publish_total=True)


pore = cell.stock(cytosol, "er_tmem38b_trimer", U)
potassium = cell.stock(cytosol, "er_lumen_potassium", U)
parts: tuple[Component, ...] = (
    TricExchange(pore=pore, cyt_ca=calcium, er_ca=stored, cyt_k=potassium_in, er_k=potassium),
    synthesis(pore, 0 * U / T, source="Optional preassembled TRIC-B pulse."),
    degradation(pore, 0.02 / T, source="Borrow TMCO1 50 T lifetime."),
)
start: dict[Stock, Quantity] = {pore: 0 * U, potassium: 0 * U}
