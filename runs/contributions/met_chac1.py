"""Cytosolic CHAC1 supplies both arms of glutathione salvage.

PMID 19109178 supports the cytosolic fraction. Count one reduced
glutathione in each complex. CHAC2 can bind the same free tripeptide.
Cleavage conserves all three amino acids and costs no ATP. Supply
5-oxoproline to OPLAH and the intact cysteinylglycine pair to LAP3.
Glutamate recovery, cysteine release and resynthesis remain separate.
Do not consume oxidized glutathione or imply constitutive expression.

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
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_oplah import cyclic
from runs.contributions.l06_oplah import dipeptide as pair
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion47724(Component):
    source = (
        "RHEA:47724. Q9BUX1, GO:0061928, PMID 27913623 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound_47724: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * gsh,
        per_cycle=[move(1, enzyme, bound_47724), spend(1, gsh)],
    )
    release = cycle(
        rate=off * bound_47724,
        per_cycle=[move(1, bound_47724, enzyme), form(1, gsh)],
    )
    convert = cycle(
        rate=turnover * bound_47724,
        per_cycle=[
            move(1, bound_47724, enzyme),
            form(1, cyclic),
            form(1, pair),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_chac1", U)
bound_47724 = cell.stock(cytosol, "chac1_bound_gsh_47724", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_chac1_enzyme_access"),
    Conversion47724(
        enzyme=enzyme, gsh=gsh, cyclic=cyclic,
        pair=pair, bound_47724=bound_47724,
    ).named("met_chac1_47724"),
    Access(pool=bound_47724, ceiling=4 / T).named("met_chac1_47724_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_47724: 0 * U,
}
