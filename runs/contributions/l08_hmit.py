"""Q96QE2 RHEA:60364. PMID 11500374 Xenopus oocyte HMIT
uptake Km about 100 µM, or 0.1 U at the SMIT2 bath scale of
1 mM/U. PMID 14749729, calcium-responsive surface appearance
in neuronal models. Assume a compatible human neuronal pulse.

Vary calcium at equal reserve and shared myo-inositol. Compare
SMIT1 Na demand and CDIPT supply. Every HMIT entry removes one
bath proton equivalent with one inositol, competing with MCT1.
Use only a short inward-driven episode without voltage feedback.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_smit2 import bath, inositol
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InositolRecruitment(Component):
    source = (
        "Assume fast calcium sensing with 0.5 U midpoint and 1 T "
        "limiting recruitment versus 4 T retrieval. Assume independent "
        "external proton activation with 1 U midpoint and 1/T saturated "
        "transport. No pH calibration of proton equivalents."
    )
    reserve: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    recruit = parameter(1 / T, nonnegative=True)
    retrieve = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.1 * U, within=(0.001, 1000))
    expose = flow(source=reserve, target=surface, rate=recruit * reserve * ca / (ca + 0.5 * U))
    recycle = flow(source=surface, target=reserve, rate=retrieve * surface)
    enter = cycle(rate=turnover * surface * bath / (km + bath) * ho / (1 * U + ho),
                  per_cycle=[move(1, bath, free), move(1, ho, hi)], publish_extent=True)


reserve = cell.stock(cytosol, "vesicular_hmit", U)
surface = cell.stock(cytosol, "surface_hmit", U)
route = InositolRecruitment(reserve=reserve, surface=surface, ca=calcium,
                            bath=bath, free=inositol, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    route, Access(pool=reserve).named("hmit_reserve_access"),
    synthesis(reserve, 0 * U / T, source="Optional presynthesized carrier supply."),
    degradation(reserve, 0.1 / T, source="Assume 10 T lifetime while internal."),
)
start: dict[Stock, Quantity] = {reserve: 0 * U, surface: 0 * U}
