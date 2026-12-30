"""TMTC1 diverts ER dolichol phosphate mannose to eligible protein serines.

Assume an ER luminal cadherin-family cohort distinct from the
explicit CDH1 sites in the TMTC2 and TMTC3 reactions. Genetic
evidence for O-mannosylation does not identify these particular
acceptors. Each site retains one alpha-mannose and returns one
Dol-P to the shared lipid carrier inventory as in l02_tmtc2.
PIGB draws from the same donor. No peptide abundance is inferred.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
Assume a low maintained population. Initial supply balances loss of
0.05 U free sites, independent of substrate. Only free sites undergo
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
from runs.contributions.l02_dolichol import dol_p as released
from runs.contributions.l12_pigb import donor
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion17377(Component):
    source = (
        "RHEA:17377. Q8IUR5, PMID 28973932, GO:0035269 IMP. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    bound_17377: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * bare,
        per_cycle=[move(1, enzyme, bound_17377), spend(1, bare)],
    )
    release = cycle(
        rate=off * bound_17377,
        per_cycle=[move(1, bound_17377, enzyme), form(1, bare)],
    )
    convert = cycle(
        rate=turnover * bound_17377 * donor / (half + donor),
        per_cycle=[
            move(1, bound_17377, enzyme),
            spend(1, donor),
            form(1, modified),
            form(1, released),
        ],
        publish_extent=True,
    )


bare = cell.stock(cytosol, "er_tmtc1_cadherin_ser_site", U)
modified = cell.stock(cytosol, "er_tmtc1_cadherin_o_man_ser_site", U)
enzyme = cell.stock(cytosol, "er_active_tmtc1", U)
bound_17377 = cell.stock(cytosol, "tmtc1_bound_bare_17377", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.05 * 0.02 * U / T, source="Assume effective delivery balancing 0.05 U free enzyme."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_tmtc1_enzyme_access"),
    Conversion17377(
        enzyme=enzyme, bare=bare, donor=donor,
        modified=modified, released=released, bound_17377=bound_17377,
    ).named("met_tmtc1_17377"),
    Access(pool=bound_17377, ceiling=4 / T).named("met_tmtc1_17377_bound_access"),
)
start: dict[Stock, Quantity] = {
    bare: 0 * U,
    modified: 0 * U,
    enzyme: 0.05 * U,
    bound_17377: 0 * U,
}
