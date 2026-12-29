"""Compare ATL2 opening at fixed total pair equivalents.

Hold contacts and ATL1 constant. Follow consumption by ATL1 and ATL3,
total fusion and GTP. Each ATL2 attempt charges two GTP regardless of
outcome. Opening changes competence without supplying new chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_atl1 import AtlastinFusion, contacts, fused
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FusionCompetence(Component):
    source = (
        "Q8NHH9 RHEA:19669. PMC9949273 human ATL2-1 liposome and "
        "microsome comparisons support context-dependent fusion and "
        "C-terminal regulation. Assume reversible access to competent "
        "trans pairs, without assigning an endogenous activator. Choose "
        "0.5/T opening and 1/T return to keep competent pairs a minority. "
        "Borrow ATL1 attempt rates only for that fraction. Share with "
        "loss above two pools/T and use l11_atl3 contact allocation."
    )
    latent: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(latent, capacity=limit * latent, grant=proportional)
    opening = parameter(0.5 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    enable = flow(source=latent, target=competent, rate=opening * latent)
    restrict = flow(source=competent, target=latent, rate=closing * competent)


latent = cell.stock(cytosol, "er_latent_atl2_1_pairs", U)
active = cell.stock(cytosol, "er_active_atl2_1_pairs", U)
switch = FusionCompetence(latent=latent, competent=active)
fusion = AtlastinFusion(pairs=active, open_contacts=contacts, fused=fused,
                        donor=gtp, spent=gdp, phosphate=phosphate_c).named("atl2_fusion")
supply = synthesis(latent, 0 * U / T, source="Optional nonneuronal pair cohort.")
loss = degradation(latent, 0.1 / T, source="Borrow ATL1 lifetime, competent pairs protected.")
parts: tuple[Component, ...] = (switch, fusion, supply, loss)
start: dict[Stock, Quantity] = {latent: 0 * U, active: 0 * U}
