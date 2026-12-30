"""Apical NPT4 exports cytosolic urate into the URAT1 substrate pool.

GO:0015143 and the apical plasma membrane annotation support this
carrier and topology. Use a renal apical aliquot. Assume an initial
outward interval at fixed permissive voltage and chloride. No sodium
or phosphate stoichiometry follows from the family name. The occupied
site retains one urate until export or retreat. Extracellular urate
can reenter via URAT1. Omit reversed voltage and sustained transport
across other epithelial surfaces.
Assume one independent 3 U sodium factor for each ion delivered.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 10 T mean residence. The 4/T access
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
from runs.contributions.l11_urat1 import urate
from runs.contributions.l11_urat1 import urate_o as external
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion15143(Component):
    source = (
        "GO:0015143. O00476, PMID 20810651 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    urate: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    bound_15143: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * urate,
        per_cycle=[move(1, enzyme, bound_15143), spend(1, urate)],
    )
    release = cycle(
        rate=off * bound_15143,
        per_cycle=[move(1, bound_15143, enzyme), form(1, urate)],
    )
    convert = cycle(
        rate=turnover * bound_15143,
        per_cycle=[
            move(1, bound_15143, enzyme),
            form(1, external),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "apical_slc17a3", U)
bound_15143 = cell.stock(cytosol, "slc17a3_urate_bound_urate_15143", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_slc17a3_urate_enzyme_access"),
    Conversion15143(
        enzyme=enzyme, urate=urate, external=external,
        bound_15143=bound_15143,
    ).named("met_slc17a3_urate_15143"),
    Access(pool=bound_15143, ceiling=4 / T).named("met_slc17a3_urate_15143_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_15143: 0 * U,
}
