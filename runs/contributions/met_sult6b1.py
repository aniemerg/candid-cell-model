"""Conditional cytosolic SULT6B1 transfers activated sulfate to thyroxine.

Use the UniProt thyroxine reaction as a conditional substrate
assignment. The general sulfotransferase annotation alone does not
measure this specificity. Draw T4 from the pool shared with DIO3.
All four iodines remain on the sulfate ester. One PAPS becomes one
PAP for BPNT1, competing with bile acid sulfation. Leave ester export
and further processing open.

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
from runs.contributions.l01_dio3 import t4
from runs.contributions.l10_sult2b1 import paps
from runs.contributions.l12_bpnt1 import pap
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion26422(Component):
    source = (
        "RHEA:26422. Q6IMI4, GO:0008146 IBA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    t4: Stock = reads_amount(U)
    paps: Stock = reads_amount(U)
    sulfated: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    bound_26422: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * t4,
        per_cycle=[move(1, enzyme, bound_26422), spend(1, t4)],
    )
    release = cycle(
        rate=off * bound_26422,
        per_cycle=[move(1, bound_26422, enzyme), form(1, t4)],
    )
    convert = cycle(
        rate=turnover * bound_26422 * paps / (half + paps),
        per_cycle=[
            move(1, bound_26422, enzyme),
            spend(1, paps),
            form(1, sulfated),
            form(1, pap),
        ],
        publish_extent=True,
    )


sulfated = cell.stock(cytosol, "thyroxine_sulfate", U)
enzyme = cell.stock(cytosol, "active_sult6b1", U)
bound_26422 = cell.stock(cytosol, "sult6b1_bound_t4_26422", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_sult6b1_enzyme_access"),
    Conversion26422(
        enzyme=enzyme, t4=t4, paps=paps,
        sulfated=sulfated, pap=pap, bound_26422=bound_26422,
    ).named("met_sult6b1_26422"),
    Access(pool=bound_26422, ceiling=4 / T).named("met_sult6b1_26422_bound_access"),
)
start: dict[Stock, Quantity] = {
    sulfated: 0 * U,
    enzyme: 0 * U,
    bound_26422: 0 * U,
}
