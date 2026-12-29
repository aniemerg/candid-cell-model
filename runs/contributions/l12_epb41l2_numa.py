"""UPB-O43491-Q14980. Anaphase 4.1G sites hold NuMA at the cortex.

PMID 23870127 (Kiyomitsu and Cheeseman 2013, Cell 154:391; HeLa cells).
Dynein reaches the cortex by two routes: G-alpha-i, LGN and NuMA, and
an anaphase-specific route that needs 4.1G or 4.1R and NuMA. l12_numa1
owns the first. Add the second on its own cortical sites. PMID 16254212
and PMID 18023480 concern TRPC4 and the Fc gamma RI tail, not NuMA.

Retention at 4.1G draws on the same mitotic NuMA dimers, free dynein
and free dynactin as the LGN route, the spindle-end route in
l01_numa_end and kinetochore and BICD2 loading. Compare those as 4.1G
sites vary at matched NuMA while cyclin B1-CDK1 falls.

Anaphase is read from cytosolic cyclin B1-CDK1, not from a clock.
Kotak, Busso and Gonczy 2013 (EMBO J 32:2517, HeLa) link CDK1
phosphorylation of NuMA to weak cortical NuMA before anaphase. The
half effect at 1 U kinase is assumed. No force, spindle position or
membrane elongation is inferred from occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l11_dynactin import dynactin, dynein
from runs.contributions.l12_numa1 import numa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnaphaseCortex(Component):
    source = (
        "PMID 23870127, qualitative. All rates are assumed on the "
        "illustrative U, T scale. Borrow the l12_numa1 cortical route: "
        "1 T unit encounters, 2 T residences, one NuMA dimer contact "
        "per site, one dynein and one dynactin per anchored dimer and "
        "ordered disassembly. Pool 4.1G and 4.1R as 4.1G site "
        "equivalents. The erythroid 4.1R cohort of l01_sptb is not "
        "drawn on. Kinase is read and unchanged. The fixed capture "
        "constant absorbs NuMA dephosphorylation and its phosphatase."
    )
    numa: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(anchored, capacity=limit * anchored, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * numa * sites * half / (half + kinase),
                 per_cycle=[move(1, numa, anchored), spend(1, sites)])
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, numa), form(1, sites)])
    load = cycle(rate=recruit * anchored * motor * adaptor,
                 per_cycle=[move(1, anchored, recruited), spend(1, motor), spend(1, adaptor)],
                 publish_extent=True)
    leave = cycle(rate=release * recruited,
                  per_cycle=[move(1, recruited, anchored), form(1, motor), form(1, adaptor)])


sites, anchored, recruited = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cortical_epb41l2_sites", "cortical_epb41l2_numa", "cortical_epb41l2_numa_dynein_dynactin",
))
parts: tuple[Component, ...] = (
    AnaphaseCortex(numa=numa, sites=sites, anchored=anchored, motor=dynein, adaptor=dynactin,
                   recruited=recruited, kinase=pair).named("l12_epb41l2_numa_cortex"),
)
# Sites are a closed cortical cohort over the mitotic pulse, supplied as an
# input and absent by default. Measured hepatocyte half-lives (PMID 29449567,
# Data 2: EPB41L2 75.9 and 65.6 h, NUMA1 21.5 and 23.1 h) are interphase
# values, long beside anaphase. They have no mapping to T and set no rate.
# Both cortical states hold one site and one NuMA dimer. Recruited also
# holds one dynein and one dynactin.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
