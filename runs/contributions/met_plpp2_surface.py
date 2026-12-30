"""Surface PLPP2 releases extracellular phosphate from three lipid classes.

Assume an outward-facing population as in l11_plpp2 and use its
outside-label convention. Each site releases one orthophosphate into
the same external pool as PLPP3. Keep both C16 acyl chains on DAG,
the octanoyl chain on ceramide and the oleoyl chain on ethanolamine.
No neutral lipid flip is assumed. The short-chain ceramide is an
optional substrate cohort. Occupied PLPP2 reduces free enzyme for
LPA hydrolysis. Do not apply the dioleoyl-PA midpoint to these lipids.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_plpp3 import phosphate as pi
from runs.contributions.l11_plpp2 import enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion43236(Component):
    source = (
        "RHEA:43236. O43688, PMIDs 9705349 and 9607309. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_43236: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * pa,
        per_cycle=[move(1, enzyme, bound_43236), spend(1, pa)],
    )
    release = cycle(
        rate=off * bound_43236,
        per_cycle=[move(1, bound_43236, enzyme), form(1, pa)],
    )
    convert = cycle(
        rate=turnover * bound_43236,
        per_cycle=[
            move(1, bound_43236, enzyme),
            form(1, dag),
            form(1, pi),
        ],
        publish_extent=True,
    )


class Conversion62040(Component):
    source = (
        "RHEA:62040. O43688, PMIDs 9705349 and 9607309. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    cerp: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_62040: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * cerp,
        per_cycle=[move(1, enzyme, bound_62040), spend(1, cerp)],
    )
    release = cycle(
        rate=off * bound_62040,
        per_cycle=[move(1, bound_62040, enzyme), form(1, cerp)],
    )
    convert = cycle(
        rate=turnover * bound_62040,
        per_cycle=[
            move(1, bound_62040, enzyme),
            form(1, cer),
            form(1, pi),
        ],
        publish_extent=True,
    )


class Conversion62160(Component):
    source = (
        "RHEA:62160. O43688, PMIDs 9705349 and 9607309. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    oeap: Stock = reads_amount(U)
    oea: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_62160: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * oeap,
        per_cycle=[move(1, enzyme, bound_62160), spend(1, oeap)],
    )
    release = cycle(
        rate=off * bound_62160,
        per_cycle=[move(1, bound_62160, enzyme), form(1, oeap)],
    )
    convert = cycle(
        rate=turnover * bound_62160,
        per_cycle=[
            move(1, bound_62160, enzyme),
            form(1, oea),
            form(1, pi),
        ],
        publish_extent=True,
    )


pa = cell.stock(cytosol, "outside_dipalmitoyl_pa", U)
dag = cell.stock(cytosol, "outside_dipalmitoyl_dag", U)
cerp = cell.stock(cytosol, "outside_octanoyl_ceramide_1_phosphate", U)
cer = cell.stock(cytosol, "outside_octanoyl_ceramide", U)
oeap = cell.stock(cytosol, "outside_oleoylethanolamine_phosphate", U)
oea = cell.stock(cytosol, "outside_oleoylethanolamine", U)
bound_43236 = cell.stock(cytosol, "outside_plpp2_surface_bound_pa_43236", U)
bound_62040 = cell.stock(cytosol, "outside_plpp2_surface_bound_cerp_62040", U)
bound_62160 = cell.stock(cytosol, "outside_plpp2_surface_bound_oeap_62160", U)
parts: tuple[Component, ...] = (
    Conversion43236(
        enzyme=enzyme, pa=pa, dag=dag,
        pi=pi, bound_43236=bound_43236,
    ).named("met_plpp2_surface_43236"),
    Access(pool=bound_43236, ceiling=4 / T).named("met_plpp2_surface_43236_bound_access"),
    Conversion62040(
        enzyme=enzyme, cerp=cerp, cer=cer,
        pi=pi, bound_62040=bound_62040,
    ).named("met_plpp2_surface_62040"),
    Access(pool=bound_62040, ceiling=4 / T).named("met_plpp2_surface_62040_bound_access"),
    Conversion62160(
        enzyme=enzyme, oeap=oeap, oea=oea,
        pi=pi, bound_62160=bound_62160,
    ).named("met_plpp2_surface_62160"),
    Access(pool=bound_62160, ceiling=4 / T).named("met_plpp2_surface_62160_bound_access"),
)
start: dict[Stock, Quantity] = {
    pa: 0 * U,
    dag: 0 * U,
    cerp: 0 * U,
    cer: 0 * U,
    oeap: 0 * U,
    oea: 0 * U,
    bound_43236: 0 * U,
    bound_62040: 0 * U,
    bound_62160: 0 * U,
}
