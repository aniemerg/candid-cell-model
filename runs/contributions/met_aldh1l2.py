"""Matrix ALDH1L2 diverts a formyl group to carbon dioxide and reduces NADP+.

Reactome R-HSA-6808487 supplies the matrix context. MTHFD2L forms
the 10-formyl isomer. Its oxidation returns reduced folate to the
SHMT2 and DMGDH pool. No 5-formyl store is spent. Carbon enters
matrix CO2 instead of formate via MTHFD1L. No ATP is formed here.
One NADPH is available to matrix reductases per completed oxidation.
Assume net oxidation without resolving intermediate transfer through
the enzyme or the polyglutamate length of the folate.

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
from runs.contributions.l02_mthfd2l import formyl
from runs.contributions.l03_p5cs import nadp
from runs.contributions.l03_p5cs import nadph
from runs.contributions.l09_dmgdh import thf
from runs.contributions.l10_idh3 import co2
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Conversion10180(Component):
    source = (
        "RHEA:10180. Q3SY69, GO:0016155, PMID 21238436 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    formyl: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    thf: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    bound_10180: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * formyl,
        per_cycle=[move(1, enzyme, bound_10180), spend(1, formyl)],
    )
    release = cycle(
        rate=off * bound_10180,
        per_cycle=[move(1, bound_10180, enzyme), form(1, formyl)],
    )
    convert = cycle(
        rate=turnover * bound_10180 * nadp / (half + nadp),
        per_cycle=[
            move(1, bound_10180, enzyme),
            spend(1, nadp),
            form(1, thf),
            form(1, co2),
            form(1, nadph),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "matrix_aldh1l2", U)
bound_10180 = cell.stock(matrix, "aldh1l2_bound_formyl_10180", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_aldh1l2_enzyme_access"),
    Conversion10180(
        enzyme=enzyme, formyl=formyl, nadp=nadp,
        thf=thf, co2=co2, nadph=nadph, bound_10180=bound_10180,
    ).named("met_aldh1l2_10180"),
    Access(pool=bound_10180, ceiling=4 / T).named("met_aldh1l2_10180_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_10180: 0 * U,
}
