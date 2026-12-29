"""R-HSA-9664850, PMID 26344566. In mammalian cells PEX5
recruits ATM to the peroxisomal surface. Use the existing short
receptor as the PTS1-binding cohort, excluding simultaneous ACOT4
capture. Do not send the kinase into the matrix. Count a complex
in both cytosolic receptor and ATM totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5 import pex5
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AtmBinding(Component):
    source = (
        "Assume one competent cytosolic ATM equivalent per PEX5. "
        "Borrow PTS1 unit-input encounter and 2 T reversible residence. "
        "Binding alone does not consume ATP or modify the receptor."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * kinase * receptor,
                 per_cycle=[spend(1, kinase), move(1, receptor, bound)])
    release = cycle(rate=off * bound,
                    per_cycle=[form(1, kinase), move(1, bound, receptor)])


atm = cell.stock(cytosol, "pex5_accessible_atm", U)
bound = cell.stock(cytosol, "atm_pex5", U)
parts: tuple[Component, ...] = (
    AtmBinding(kinase=atm, receptor=pex5, bound=bound),
    Access(pool=pex5).named("free_pex5_access"),
    Access(pool=atm).named("cytosolic_atm_access"),
    synthesis(atm, 0 * U / T, source="Conditional pulse of PEX5-binding ATM."),
    degradation(atm, 0.1 / T, source="Assume 10 T idle lifetime, bound ATM protected."),
)
start: dict[Stock, Quantity] = {atm: 0 * U, bound: 0 * U}
