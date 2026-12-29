"""Two TGS1 transfers accelerate delivery of the DDX20-derived U2 cohort.

Q96RS0 RHEA:78471, PMID 18775984. The human catalytic domain's
5 µM SAM and 30 µM m7GDP Km values cannot set whole snRNP affinity.
Assume two separate encounters of a cap with one shared enzyme pool,
equal apparent affinity for m7G and m2,7G and rapid SAM exchange.
Buffer protons. PMC1630493 supports a TMG-dependent import advantage
with alternative somatic import. Interpret l04_ddx20's existing
delivery as the Sm-dependent route available from the starting m7G
form. No additional RNA created. Retain basal import after either
transfer so first methylation cannot strand the intermediate.

With matched compact U2 input, vary active TGS1. Each cytosolic
particle carries one Sm core. Each transfer makes one SAH. Import
pools cap states for nuclear U2AF recognition. Only the final cap
gets an extra snurportin-dependent rate, with import factors buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_smn import delivery
from runs.contributions.l04_ddx20 import particle
from runs.contributions.l04_u2af import free_u2
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class U2CapMaturation(Component):
    source = (
        "PMID 18775984. Assume 1 U half responses and 1/T turnover. "
        "Assume twofold faster TMG delivery relative to l01_smn."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    _hazard = turnover * (enzyme / (1 * U + mono + di)) * (donor / (1 * U + donor))
    first = cycle(rate=_hazard * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=_hazard * di, per_cycle=[move(1, di, tri), move(1, donor, spent)],
                   publish_extent=True)
    basal = flow(source=di, target=nuclear, rate=delivery.transit * di)
    assisted = flow(source=tri, target=nuclear, rate=gain * delivery.transit * tri, publish_total=True)


enzyme = cell.stock(cytosol, "active_tgs1", U)
di = cell.stock(cytosol, "u2_sm_dimethyl_cap", U)
tri = cell.stock(cytosol, "u2_sm_trimethyl_cap", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.04 * U / T, source="Assume replacement at 1 U."),
    degradation(enzyme, 0.04 / T, source="Borrow DDX20 25 T lifetime."),
    RemodelerAccess(pool=particle).named("u2_sm_m7g_access"),
    RemodelerAccess(pool=di).named("u2_sm_dimethyl_access"),
    U2CapMaturation(enzyme=enzyme, mono=particle, di=di, tri=tri, donor=sam, spent=sah, nuclear=free_u2),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, di: 0 * U, tri: 0 * U}
