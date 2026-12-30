"""A membrane-recruited PLCB1 population couples GNA11 activity to PIP2 cleavage.

Use only cytoplasmic PLCB1 competent to reach the inner surface.
Exclude nuclear membrane sites. Borrow GNA11-GTP as a nonconsuming
Gq-family input as in l05_plcb4, with an illustrative 1 U midpoint
and permissive calcium. Hydrolysis retains two acyl chains on DAG
for DGKA and all three phosphates on soluble Ins(1,4,5)P3. It does
not itself hydrolyze GTP. PIP2 depletion can limit other PLC routes.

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
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l11_rgs3 import active as gna11
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion33179(Component):
    source = (
        "RHEA:33179. Q9NQ66, PMID 9188725. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pip2: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    bound_33179: Stock = reads_amount(U)
    gna11: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ki = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * pip2 * gna11 / (ki + gna11),
        per_cycle=[move(1, enzyme, bound_33179), spend(1, pip2)],
    )
    release = cycle(
        rate=off * bound_33179,
        per_cycle=[move(1, bound_33179, enzyme), form(1, pip2)],
    )
    convert = cycle(
        rate=turnover * bound_33179,
        per_cycle=[
            move(1, bound_33179, enzyme),
            form(1, dag),
            form(1, ip3),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "surface_competent_plcb1", U)
bound_33179 = cell.stock(cytosol, "plcb1_bound_pip2_33179", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_plcb1_enzyme_access"),
    Conversion33179(
        enzyme=enzyme, pip2=pip2, dag=dag,
        ip3=ip3, bound_33179=bound_33179, gna11=gna11,
    ).named("met_plcb1_33179"),
    Access(pool=bound_33179, ceiling=4 / T).named("met_plcb1_33179_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_33179: 0 * U,
}
