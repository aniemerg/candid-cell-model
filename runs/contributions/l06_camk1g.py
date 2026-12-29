"""Optional neuronal kinase cohort. Compare cap recruitment at equal
calcium input with or without available CAMK1G. Count primed and free
kinase separately and one ATP per activation or scaffold transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_adipor1 import camkk2, calcium
from runs.contributions.l06_camk1 import marked
from runs.contributions.l06_eif4g3 import free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GammaActivation(Component):
    source = (
        "PMID 22514323 neuronal CaMKI gamma dependence of translation. "
        "Assume CAMKK2 supplies the upstream CaMKK activity and gamma "
        "can directly modify available EIF4G3 by CaMKI analogy. Borrow "
        "l03_adipor1 rapid CaM response, midpoint 1 U, and 1/(U^2 T) "
        "for both transfers. Count Ca as a reversible signal. Restrict "
        "to cytosol-accessible kinase during a short activation pulse."
    )
    upstream: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=limit * kinase, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _responsive = signal / (1 * U + signal)
    activate = cycle(rate=activity * upstream * _responsive * kinase * atp,
                     per_cycle=[move(1, kinase, primed), move(1, atp, adp)])
    modify = cycle(rate=activity * primed * _responsive * scaffold * atp,
                   per_cycle=[move(1, scaffold, product), move(1, atp, adp)], publish_extent=True)


available = cell.stock(cytosol, "available_camk1g", U)
primed = cell.stock(cytosol, "primed_camk1g", U)
parts: tuple[Component, ...] = (
    GammaActivation(upstream=camkk2, signal=calcium, kinase=available, primed=primed,
                    scaffold=free, product=marked, atp=atp_c, adp=adp_c),
    synthesis(available, 0 * U / T, source="Only a conditional neuronal input."),
    *(degradation(s, 0.1 / T, source="Borrow CAMK1 10 T lifetime.") for s in (available, primed)),
)
start: dict[Stock, Quantity] = {available: 0 * U, primed: 0 * U}
