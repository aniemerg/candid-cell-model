"""Outward PLPP1 partitions activity between two external lipid phosphates.

O14494, GO:0008195 and GO:0042392, PMID 9705349. Use the apical
membrane context of PMID 14527693. Assume outer leaflet access and
permissive water and pH. Follow a representative dioleoyl phosphatidate
cohort without inferring acyl selectivity. Its two acyl groups stay
with the 1,2-diacylglycerol available for inward movement through
the existing PLPP2 product route. The S1P arm preserves sphingosine
and joins the PLPP3 external base pool before any subsequent uptake.
One free phosphate remains outside for either hydrolysis. Do not
substitute cytosolic phosphatidate, internal S1P or a Golgi lipid.

Use the sum of the two mature outputs from bl_ost_plpp1.
Their existing client owns delivery through ER processing and loss
of both free forms. Assume rapid access to the outer surface.
An illustrative fraction of 0.5 of either form is active there.
No catalytic or targeting advantage is assigned to the tracked
glycan. No additional protein is made, sequestered or degraded.

Approximate rapid competition with a single site per accessible
molecule. Substrate occupancy uses one common denominator. The sum
of the fluxes cannot exceed the largest turnover times accessible
enzyme. Midpoints in U and turnover coefficients in 1/T are
assumptions. They do not establish physiological selectivity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.bl_ost_plpp1 import client
from runs.contributions.l06_plpp3 import outside_base as base, outside_s1p as s1p, phosphate
from runs.contributions.l11_plpp2 import outer as dag, pa


class SurfaceLipidHydrolysis(Component):
    source = (
        "O14494 RHEA:27429, RHEA:27518. "
        "Assume common catalytic access for the plain and processed "
        "forms. Collapse rapid binding into competition for free sites."
    )
    plain: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    s1p: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    accessible = parameter(0.5, within=(0, 1))
    pa_half = parameter(1 * U, within=(0.001, 1000))
    pa_turnover = parameter(1 / T, nonnegative=True)
    s1p_half = parameter(1 * U, within=(0.001, 1000))
    s1p_turnover = parameter(1 / T, nonnegative=True)
    _sites = accessible * (plain + processed)
    _pa = pa / pa_half
    _s1p = s1p / s1p_half
    _free = _sites / (1 + _pa + _s1p)
    # RHEA:27429
    hydrolyze_pa = cycle(
        rate=pa_turnover * _free * _pa,
        per_cycle=[move(1, pa, dag), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:27518
    hydrolyze_s1p = cycle(
        rate=s1p_turnover * _free * _s1p,
        per_cycle=[move(1, s1p, base), form(1, phosphate)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    SurfaceLipidHydrolysis(
        plain=client.plain, processed=client.processed,
        pa=pa,
        dag=dag,
        s1p=s1p,
        base=base,
        phosphate=phosphate,
    ).named("met_plpp1_outer"),
)
start: dict[Stock, Quantity] = {}
