"""Optional islet alpha2A response to noradrenaline.

Suppress unresolved Go receptor_drive in the comparison. At matched
NET and agonist vary alpha2A, measuring Gi2 turnover and accessible
beta-gamma competing for Gs assembly. One noradrenaline per bound
receptor. Count beta-gamma within active Gi2 but separately after Go
exchange as in the respective shared cycles. No insulin yield inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_adra2c import AlphaTwoC, external, gi, resting, Access
from runs.contributions.l11_grm6 import GoActivation, trimer, active, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlphaTwoA(AlphaTwoC):
    source = (
        "R-HSA-400092, PMID 19965390 human islet alpha2A expression "
        "and secretion. Borrow alpha2C noradrenaline binding and Gi2 "
        "exchange rates. Select Gi2 as an available Gi alternative."
    )


class IsletGo(GoActivation):
    source = (
        "R-HSA-400092 alternative Go coupling. Assume available "
        "GNAO1 and rapid receptor reuse with unsaturated encounters "
        "at 1/(U² T), as for the Gi2 arm. No isoform preference inferred."
    )


receptor = cell.stock(cytosol, "surface_adra2a", U)
bound = cell.stock(cytosol, "noradrenaline_adra2a", U)
parts: tuple[Component, ...] = (
    AlphaTwoA(peptide=external, free=receptor, bound=bound, ready=resting, active=gi, gtp=gtp, gdp=gdp),
    IsletGo(receptor=bound, resting=trimer, active=active, partner=partner, gtp=gtp, gdp=gdp),
    Access(pool=receptor).named("adra2a_access"),
    synthesis(receptor, 0 * U / T, source="Optional surface alpha2A pulse."),
    degradation(receptor, 0.05 / T, source="Borrow free alpha2C mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, bound: 0 * U}
