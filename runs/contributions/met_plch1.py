"""PLCH1 couples a calcium-permissive membrane cohort to DAG and IP3.

Assume access to the inner surface PI(4,5)P2 shared with SYNJ2.
Use exchangeable cytosolic calcium as a permissive signal with
an assumed 1 U midpoint, no calcium loss and no borrowed PLCH2
beta-gamma activation. The enzymatic annotation does not establish
this calcium gain or surface fraction. Both acyl chains enter DAG
while the three phosphorus atoms remain on soluble Ins(1,4,5)P3.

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
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l05_bdkrb2 import pip2
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion33179(Component):
    source = (
        "RHEA:33179. Q4KWH8, PMID 15702972. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    pip2: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    bound_33179: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ki = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * pip2 * calcium / (ki + calcium),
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


enzyme = cell.stock(cytosol, "surface_competent_plch1", U)
bound_33179 = cell.stock(cytosol, "plch1_bound_pip2_33179", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_plch1_enzyme_access"),
    Conversion33179(
        enzyme=enzyme, pip2=pip2, dag=dag,
        ip3=ip3, bound_33179=bound_33179, calcium=calcium,
    ).named("met_plch1_33179"),
    Access(pool=bound_33179, ceiling=4 / T).named("met_plch1_33179_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_33179: 0 * U,
}
