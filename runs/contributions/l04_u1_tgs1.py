"""Add the Sm-loaded U1 branch to shared TGS1 methylation.

R-HSA-191784 and human TGS1 structure PMC2709555 support two N2
methyl transfers following cytosolic Sm assembly. Reuse l07_tgs1
enzyme production and rapid SAM exchange. Model a low-occupancy U1
cohort small relative to its U2 comparator's 1 U saturation scale.
Ignore competition at the enzyme binding site in this limit. Both
cohorts still draw on the same donor. Protons implicit.

PMC1630493 motivates retaining somatic basal entry for each cap state.
In the extra TMG route assume one SNUPN and SMN per particle. Compare 0.1
and 1 U carrier at matched SMN RNA input. Include di, tri, staged, bound and
l04_snupn.loaded in U1. Sum both transfer extents for SAH. Import and
return of snurportin now use explicit receptor pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l01_smn as smn, l07_tgs1 as tgs
from runs.contributions.l04_u1 import free_u1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# The class below has a port named smn, which hides the module of that name in its body.
_delivery = smn.delivery

class U1CapMaturation(Component):
    source = (
        "R-HSA-191784. Borrow 1/T TGS1 turnover, equal substrate weights "
        "and 1 U donor half-response. Assume 1/T capture at unit carrier "
        "and explicit import after capture. Reuse SNRPA U1 allocation."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    smn: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    _hazard = activity * enzyme * donor / (1 * U + donor)
    first = cycle(rate=_hazard * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=_hazard * di, per_cycle=[move(1, di, tri), move(1, donor, spent)],
                   publish_extent=True)
    basal_di = flow(source=di, target=nuclear, rate=_delivery.transit * di)
    basal_tri = flow(source=tri, target=nuclear, rate=_delivery.transit * tri)
    # R-HSA-191763 and PMID 12095920. Assume reversible SMN
    # reassociation before cap capture on the explicitly routed U1
    # cohort. Borrow a 1 T residence in each state. Include staged
    # and bound alongside loaded in the SMN balance. Compare 0.1 vs
    # 1 U free SNUPN and follow KPNB1 loading and available SMN.
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    stage = cycle(rate=association * smn * tri,
                  per_cycle=[spend(1, smn), move(1, tri, staged)])
    disengage = cycle(rate=release * staged,
                      per_cycle=[form(1, smn), move(1, staged, tri)])
    bind = cycle(rate=capture * carrier * staged,
                 per_cycle=[spend(1, carrier), move(1, staged, bound)], publish_extent=True)
    unbind = cycle(rate=release * bound,
                   per_cycle=[form(1, carrier), move(1, bound, staged)])


di = cell.stock(cytosol, "u1_sm_dimethyl_cap", U)
tri = cell.stock(cytosol, "u1_sm_trimethyl_cap", U)
carrier = cell.stock(cytosol, "free_snupn", U)
staged = cell.stock(cytosol, "smn_tmg_u1", U)
bound = cell.stock(cytosol, "snupn_tmg_u1", U)
route = U1CapMaturation(enzyme=tgs.enzyme, mono=smn.particle, di=di, tri=tri,
                        smn=smn.smn, staged=staged,
                        donor=tgs.sam, spent=tgs.sah, carrier=carrier, bound=bound, nuclear=free_u1)
parts: tuple[Component, ...] = (
    route, RemodelerAccess(pool=di).named("u1_dimethyl_access"),
    RemodelerAccess(pool=staged).named("smn_tmg_u1_access"),
    RemodelerAccess(pool=bound).named("smn_snupn_u1_access"),
    RemodelerAccess(pool=tri).named("u1_trimethyl_access"),
)
start: dict[Stock, Quantity] = {di: 0 * U, tri: 0 * U, staged: 0 * U, carrier: 0 * U, bound: 0 * U}
