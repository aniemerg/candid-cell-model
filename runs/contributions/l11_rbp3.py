"""Optional extracellular handoff between the RPE and rod scenarios.
Use as paired boundary cohorts with shared bookkeeping, not as a
single cell expressing both programs. Keep each side's retinoids
distinct. Vary free IRBP and compare rhodopsin regeneration and LRAT
ester formation. Count one retinoid and one carrier site in either
loaded state, including both in the overall retinoid balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rho import retinal as rod_cis
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_rdh8 import alcohol as rod_trans
from runs.contributions.l11_rbp1 import retinol as rpe_trans
from runs.contributions.l11_rpe65 import retinal as rpe_cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IrbpTransfer(Component):
    source = (
        "P10745 PMID 2118660 bovine IRBP promotes pigment recovery "
        "in toad rods, Exp Eye Res PII 0014483590900572 cultured human "
        "RPE accepts IRBP-bound all-trans retinol. Assume one mobile "
        "site equivalent per transfer, no protein stoichiometry inferred. "
        "Lump apical release into carrier loading, unloading into "
        "recipient uptake. Assume directional trapping over a short "
        "pulse by rod opsin and RPE esterification. Use free retinoids "
        "only, no direct stripping of CRALBP. Assume 1 T encounters "
        "as for rod opsin and a 2 T extracellular residence in both "
        "directions. No carrier turnover or concentration calibration."
    )
    source_pool: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    take = cycle(rate=binding * source_pool * carrier,
                 per_cycle=[move(1, carrier, loaded), spend(1, source_pool)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, carrier), form(1, recipient)], publish_extent=True)


free, outbound, returning = (
    cell.stock(cytosol, name, U) for name in (
        "interphotoreceptor_irbp_sites", "irbp_11_cis_retinal", "irbp_all_trans_retinol",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("irbp_sites_access"),
    IrbpTransfer(source_pool=rpe_cis, carrier=free, loaded=outbound, recipient=rod_cis).named("irbp_to_rod"),
    IrbpTransfer(source_pool=rod_trans, carrier=free, loaded=returning, recipient=rpe_trans).named("irbp_to_rpe"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, outbound, returning)}
