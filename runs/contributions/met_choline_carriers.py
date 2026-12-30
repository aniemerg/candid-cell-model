"""Two independent surface proteins can supply cytosolic choline to CHKB.

PMIDs 20858707 and 40526720 support plasma membrane populations of
SLC22A3 and SLC35F2 respectively. Assume an initial inward interval
at fixed electrochemical conditions, with one choline per occupied
site. The two site populations share only the finite extracellular
and cytosolic choline pools. Keep both distinct from sodium-coupled
CHT1. No specific coupling ion or expression ratio is established by
the choline activity. Entry leaves phosphorylation and ATP use to
cytosolic choline kinases. Reverse flow remains unresolved.
Assume one independent 3 U sodium factor for each ion delivered.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 50 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_chkb import choline
from runs.contributions.l08_cht1 import outside as external
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion1(Component):
    source = (
        "O75751 GO:0015220. GO:0015220, PMID 40972734 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    oct: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    bound_1: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * oct * external,
        per_cycle=[move(1, oct, bound_1), spend(1, external)],
    )
    release = cycle(
        rate=off * bound_1,
        per_cycle=[move(1, bound_1, oct), form(1, external)],
    )
    convert = cycle(
        rate=turnover * bound_1,
        per_cycle=[
            move(1, bound_1, oct),
            form(1, choline),
        ],
        publish_extent=True,
    )


class Conversion2(Component):
    source = (
        "Q8IXU6 GO:0015220. GO:0015220, PMID 40972734 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    bound_2: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * carrier * external,
        per_cycle=[move(1, carrier, bound_2), spend(1, external)],
    )
    release = cycle(
        rate=off * bound_2,
        per_cycle=[move(1, bound_2, carrier), form(1, external)],
    )
    convert = cycle(
        rate=turnover * bound_2,
        per_cycle=[
            move(1, bound_2, carrier),
            form(1, choline),
        ],
        publish_extent=True,
    )


oct = cell.stock(cytosol, "surface_slc22a3", U)
carrier = cell.stock(cytosol, "surface_slc35f2", U)
bound_1 = cell.stock(cytosol, "outside_choline_carriers_bound_external_1", U)
bound_2 = cell.stock(cytosol, "outside_choline_carriers_bound_external_2", U)
parts: tuple[Component, ...] = (
    synthesis(oct, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(oct, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=oct, ceiling=4 / T).named("met_choline_carriers_oct_access"),
    synthesis(carrier, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(carrier, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=carrier, ceiling=4 / T).named("met_choline_carriers_carrier_access"),
    Conversion1(
        oct=oct, external=external, choline=choline,
        bound_1=bound_1,
    ).named("met_choline_carriers_1"),
    Access(pool=bound_1, ceiling=4 / T).named("met_choline_carriers_1_bound_access"),
    Conversion2(
        carrier=carrier, external=external, choline=choline,
        bound_2=bound_2,
    ).named("met_choline_carriers_2"),
    Access(pool=bound_2, ceiling=4 / T).named("met_choline_carriers_2_bound_access"),
)
start: dict[Stock, Quantity] = {
    oct: 0 * U,
    carrier: 0 * U,
    bound_1: 0 * U,
    bound_2: 0 * U,
}
