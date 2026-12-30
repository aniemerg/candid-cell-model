"""Golgi ACER2 and SGMS2 compete for ceramide delivered by CERT.

GO:0017040 supports ACER2 amide cleavage. GO:0033188 supports SGMS2
head group transfer from PC. Use the Golgi fraction only (SGMS2,
PMID 14685263). Pool Golgi leaflet accessibility as in l12_osbp.
Limit acyl accounting to a compatible N-palmitoylsphingosine pulse.
No acyl selectivity or uniform identity in a mixed cohort is implied.
Count the sphingoid base and the N-acyl chain in either complex.
Hydrolysis delivers free sphingosine to the SPHK pool and palmitate
to fatty acid activation, assuming rapid access from the membrane.
Transfer leaves the amide intact in the same sphingomyelin pool as
SGMS1. One PC becomes one DAG, retaining the two donor acyl chains.
Both activities can reduce the free ceramide available to UGCG.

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
from runs.contributions.l05_pnpla2 import palmitate as acid
from runs.contributions.l09_sphingosine import lipid as base
from runs.contributions.l12_osbp import dag
from runs.contributions.l12_osbp import golgi as cer
from runs.contributions.l12_osbp import pc
from runs.contributions.l12_osbp import sm
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion20856(Component):
    source = (
        "Q5QJU3 RHEA:20856. Q5QJU3, PMID 20089856 and Q8NHU3, PMID 17982138 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    ceramidase: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    bound_20856: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * ceramidase * cer,
        per_cycle=[move(1, ceramidase, bound_20856), spend(1, cer)],
    )
    release = cycle(
        rate=off * bound_20856,
        per_cycle=[move(1, bound_20856, ceramidase), form(1, cer)],
    )
    convert = cycle(
        rate=turnover * bound_20856,
        per_cycle=[
            move(1, bound_20856, ceramidase),
            form(1, base),
            form(1, acid),
        ],
        publish_extent=True,
    )


class Conversion18765(Component):
    source = (
        "Q8NHU3 RHEA:18765. Q5QJU3, PMID 20089856 and Q8NHU3, PMID 17982138 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    synthase: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    bound_18765: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * synthase * cer,
        per_cycle=[move(1, synthase, bound_18765), spend(1, cer)],
    )
    release = cycle(
        rate=off * bound_18765,
        per_cycle=[move(1, bound_18765, synthase), form(1, cer)],
    )
    convert = cycle(
        rate=turnover * bound_18765 * pc / (half + pc),
        per_cycle=[
            move(1, bound_18765, synthase),
            spend(1, pc),
            form(1, sm),
            form(1, dag),
        ],
        publish_extent=True,
    )


ceramidase = cell.stock(cytosol, "golgi_acer2", U)
synthase = cell.stock(cytosol, "golgi_sgms2", U)
bound_20856 = cell.stock(cytosol, "golgi_ceramide_bound_cer_20856", U)
bound_18765 = cell.stock(cytosol, "golgi_ceramide_bound_cer_18765", U)
parts: tuple[Component, ...] = (
    synthesis(ceramidase, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(ceramidase, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=ceramidase, ceiling=4 / T).named("met_golgi_ceramide_ceramidase_access"),
    synthesis(synthase, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(synthase, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=synthase, ceiling=4 / T).named("met_golgi_ceramide_synthase_access"),
    Conversion20856(
        ceramidase=ceramidase, cer=cer, base=base,
        acid=acid, bound_20856=bound_20856,
    ).named("met_golgi_ceramide_20856"),
    Access(pool=bound_20856, ceiling=4 / T).named("met_golgi_ceramide_20856_bound_access"),
    Conversion18765(
        synthase=synthase, cer=cer, pc=pc,
        sm=sm, dag=dag, bound_18765=bound_18765,
    ).named("met_golgi_ceramide_18765"),
    Access(pool=bound_18765, ceiling=4 / T).named("met_golgi_ceramide_18765_bound_access"),
)
start: dict[Stock, Quantity] = {
    ceramidase: 0 * U,
    synthase: 0 * U,
    bound_20856: 0 * U,
    bound_18765: 0 * U,
}
