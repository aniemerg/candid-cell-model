"""Four free neutral amino acids compete for reversible passage through LAT4.

PMID 15659399 supports Ile, Leu and Met. PMID 30379325 supports
Phe. Assume an accessible surface population in the same finite bath
as LAT3. Use one free carrier for capture from either side. Equal
effective volumes and matching rates make equal free amounts on the
two sides the zero-net-flux condition for each amino acid. No sodium
or counter-substrate is spent. Any occupied carrier limits all four
routes. Retain amino acid identity. Methionine uses the common free
pool of ELP3 and B0AT2. Phe and Ile compete with tRNA charging.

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
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_lat3 import outside_ile as ile_o
from runs.contributions.l05_phe_delivery import outside as phe_o
from runs.contributions.l05_spr import phe
from runs.contributions.l06_iars1 import ile
from runs.contributions.l08_b0at2 import outside_met as met_o
from runs.contributions.l11_lat2 import leucine as leu
from runs.contributions.l11_lat2 import outside_leu as leu_o
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion15188(Component):
    source = (
        "GO:0015188. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ile: Stock = reads_amount(U)
    ile_o: Stock = reads_amount(U)
    bound_15188: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * ile,
        per_cycle=[move(1, enzyme, bound_15188), spend(1, ile)],
    )
    release = cycle(
        rate=off * bound_15188,
        per_cycle=[move(1, bound_15188, enzyme), form(1, ile)],
    )
    convert = cycle(
        rate=turnover * bound_15188,
        per_cycle=[
            move(1, bound_15188, enzyme),
            form(1, ile_o),
        ],
        publish_extent=True,
    )


class Conversion15190(Component):
    source = (
        "GO:0015190. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    leu: Stock = reads_amount(U)
    leu_o: Stock = reads_amount(U)
    bound_15190: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * leu,
        per_cycle=[move(1, enzyme, bound_15190), spend(1, leu)],
    )
    release = cycle(
        rate=off * bound_15190,
        per_cycle=[move(1, bound_15190, enzyme), form(1, leu)],
    )
    convert = cycle(
        rate=turnover * bound_15190,
        per_cycle=[
            move(1, bound_15190, enzyme),
            form(1, leu_o),
        ],
        publish_extent=True,
    )


class Conversion15191(Component):
    source = (
        "GO:0015191. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    met_o: Stock = reads_amount(U)
    bound_15191: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * met,
        per_cycle=[move(1, enzyme, bound_15191), spend(1, met)],
    )
    release = cycle(
        rate=off * bound_15191,
        per_cycle=[move(1, bound_15191, enzyme), form(1, met)],
    )
    convert = cycle(
        rate=turnover * bound_15191,
        per_cycle=[
            move(1, bound_15191, enzyme),
            form(1, met_o),
        ],
        publish_extent=True,
    )


class Conversion15192(Component):
    source = (
        "GO:0015192. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    phe: Stock = reads_amount(U)
    phe_o: Stock = reads_amount(U)
    bound_15192: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * phe,
        per_cycle=[move(1, enzyme, bound_15192), spend(1, phe)],
    )
    release = cycle(
        rate=off * bound_15192,
        per_cycle=[move(1, bound_15192, enzyme), form(1, phe)],
    )
    convert = cycle(
        rate=turnover * bound_15192,
        per_cycle=[
            move(1, bound_15192, enzyme),
            form(1, phe_o),
        ],
        publish_extent=True,
    )


class Conversion15188Reverse(Component):
    source = (
        "GO:0015188. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ile_o: Stock = reads_amount(U)
    ile: Stock = reads_amount(U)
    bound_15188_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * ile_o,
        per_cycle=[move(1, enzyme, bound_15188_back), spend(1, ile_o)],
    )
    release = cycle(
        rate=off * bound_15188_back,
        per_cycle=[move(1, bound_15188_back, enzyme), form(1, ile_o)],
    )
    convert = cycle(
        rate=turnover * bound_15188_back,
        per_cycle=[
            move(1, bound_15188_back, enzyme),
            form(1, ile),
        ],
        publish_extent=True,
    )


class Conversion15190Reverse(Component):
    source = (
        "GO:0015190. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    leu_o: Stock = reads_amount(U)
    leu: Stock = reads_amount(U)
    bound_15190_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * leu_o,
        per_cycle=[move(1, enzyme, bound_15190_back), spend(1, leu_o)],
    )
    release = cycle(
        rate=off * bound_15190_back,
        per_cycle=[move(1, bound_15190_back, enzyme), form(1, leu_o)],
    )
    convert = cycle(
        rate=turnover * bound_15190_back,
        per_cycle=[
            move(1, bound_15190_back, enzyme),
            form(1, leu),
        ],
        publish_extent=True,
    )


class Conversion15191Reverse(Component):
    source = (
        "GO:0015191. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    met_o: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    bound_15191_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * met_o,
        per_cycle=[move(1, enzyme, bound_15191_back), spend(1, met_o)],
    )
    release = cycle(
        rate=off * bound_15191_back,
        per_cycle=[move(1, bound_15191_back, enzyme), form(1, met_o)],
    )
    convert = cycle(
        rate=turnover * bound_15191_back,
        per_cycle=[
            move(1, bound_15191_back, enzyme),
            form(1, met),
        ],
        publish_extent=True,
    )


class Conversion15192Reverse(Component):
    source = (
        "GO:0015192. Q8N370, PMIDs 15659399 and 30379325 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    phe_o: Stock = reads_amount(U)
    phe: Stock = reads_amount(U)
    bound_15192_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * phe_o,
        per_cycle=[move(1, enzyme, bound_15192_back), spend(1, phe_o)],
    )
    release = cycle(
        rate=off * bound_15192_back,
        per_cycle=[move(1, bound_15192_back, enzyme), form(1, phe_o)],
    )
    convert = cycle(
        rate=turnover * bound_15192_back,
        per_cycle=[
            move(1, bound_15192_back, enzyme),
            form(1, phe),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "surface_lat4", U)
bound_15188 = cell.stock(cytosol, "lat4_neutral_bound_ile_15188", U)
bound_15190 = cell.stock(cytosol, "lat4_neutral_bound_leu_15190", U)
bound_15191 = cell.stock(cytosol, "lat4_neutral_bound_met_15191", U)
bound_15192 = cell.stock(cytosol, "lat4_neutral_bound_phe_15192", U)
bound_15188_back = cell.stock(cytosol, "lat4_neutral_bound_ile_o_15188_back", U)
bound_15190_back = cell.stock(cytosol, "lat4_neutral_bound_leu_o_15190_back", U)
bound_15191_back = cell.stock(cytosol, "lat4_neutral_bound_met_o_15191_back", U)
bound_15192_back = cell.stock(cytosol, "lat4_neutral_bound_phe_o_15192_back", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_lat4_neutral_enzyme_access"),
    Conversion15188(
        enzyme=enzyme, ile=ile, ile_o=ile_o,
        bound_15188=bound_15188,
    ).named("met_lat4_neutral_15188"),
    Access(pool=bound_15188, ceiling=4 / T).named("met_lat4_neutral_15188_bound_access"),
    Conversion15190(
        enzyme=enzyme, leu=leu, leu_o=leu_o,
        bound_15190=bound_15190,
    ).named("met_lat4_neutral_15190"),
    Access(pool=bound_15190, ceiling=4 / T).named("met_lat4_neutral_15190_bound_access"),
    Conversion15191(
        enzyme=enzyme, met=met, met_o=met_o,
        bound_15191=bound_15191,
    ).named("met_lat4_neutral_15191"),
    Access(pool=bound_15191, ceiling=4 / T).named("met_lat4_neutral_15191_bound_access"),
    Conversion15192(
        enzyme=enzyme, phe=phe, phe_o=phe_o,
        bound_15192=bound_15192,
    ).named("met_lat4_neutral_15192"),
    Access(pool=bound_15192, ceiling=4 / T).named("met_lat4_neutral_15192_bound_access"),
    Conversion15188Reverse(
        enzyme=enzyme, ile_o=ile_o, ile=ile,
        bound_15188_back=bound_15188_back,
    ).named("met_lat4_neutral_15188_back"),
    Access(pool=bound_15188_back, ceiling=4 / T).named("met_lat4_neutral_15188_back_bound_access"),
    Conversion15190Reverse(
        enzyme=enzyme, leu_o=leu_o, leu=leu,
        bound_15190_back=bound_15190_back,
    ).named("met_lat4_neutral_15190_back"),
    Access(pool=bound_15190_back, ceiling=4 / T).named("met_lat4_neutral_15190_back_bound_access"),
    Conversion15191Reverse(
        enzyme=enzyme, met_o=met_o, met=met,
        bound_15191_back=bound_15191_back,
    ).named("met_lat4_neutral_15191_back"),
    Access(pool=bound_15191_back, ceiling=4 / T).named("met_lat4_neutral_15191_back_bound_access"),
    Conversion15192Reverse(
        enzyme=enzyme, phe_o=phe_o, phe=phe,
        bound_15192_back=bound_15192_back,
    ).named("met_lat4_neutral_15192_back"),
    Access(pool=bound_15192_back, ceiling=4 / T).named("met_lat4_neutral_15192_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_15188: 0 * U,
    bound_15190: 0 * U,
    bound_15191: 0 * U,
    bound_15192: 0 * U,
    bound_15188_back: 0 * U,
    bound_15190_back: 0 * U,
    bound_15191_back: 0 * U,
    bound_15192_back: 0 * U,
}
