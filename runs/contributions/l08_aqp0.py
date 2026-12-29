"""P30301 RHEA:29667. PMID 23893133, bovine full-length AQP0
structural model and functional analysis. Extrapolate inhibitory
Ca-CaM gating to intact human lens fiber membrane tetramers outside
junctions. Count four pore equivalents per tetramer. Exclude cleaved
junctional AQP0 and the distinct role in adhesion.

Vary calcium at matched osmole imbalance. Inspect water recovery and
LRRC8 response alongside AQP1. Channel gating scales both directions,
preserving total water and the ideal osmotic equilibrium.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l12_aqp8 as water
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l07_camkmt import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LensPores(Component):
    source = (
        "Tracer pores in rapid equilibrium. Use mature CaM as proxy for "
        "available local CaM without depleting Ca or CaM. Assume effective "
        "quadratic Ca dependence, 1 U scales and half mobility when bound. "
        "Assume open mobility one tenth of AQP1 at equal pore amount. "
        "Borrow AQP8 equal-volume ion and water proxies."
    )
    pores: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    mobility = parameter((1 / 140) / (U * U * T), nonnegative=True)
    _weight = (ca / (1 * U)) * (ca / (1 * U)) * (cam / (1 * U))
    _rate = mobility * pores * (1 + 0.5 * _weight) / (1 + _weight)
    inward = flow(source=wo, target=wi, rate=_rate * wo * (ni + ki + ci))
    outward = flow(source=wi, target=wo, rate=_rate * wi * (no + ko + co))


active = cell.stock(cytosol, "lens_aqp0_intact_pores", U)
route = LensPores(pores=active, ca=calcium, cam=sites[3], wi=water.inside, wo=water.outside,
                  ni=water.sodium_in, no=water.sodium_out, ki=water.potassium_in,
                  ko=water.potassium_out, ci=water.chloride_in, co=water.chloride_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional lens surface pulse."),
    degradation(active, 0.01 / T, source="Assume slow loss over 100 water relaxation times."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
