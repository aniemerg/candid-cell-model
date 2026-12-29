"""Q8WTW4, CPX-6226. At fixed leucine and DEPDC5 compare
Rag-GTP and accessible LAT2 message over free NPRL2 supply.
Substitute a finite unassembled cohort for part of the initial
trimer, with the same l06_gator background input and retirement.
Count one NPRL2 and one NPRL3 in the pair and add one DEPDC5
in every completed GATOR1 including bound and modified forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gator1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GatorAssembly(Component):
    source = (
        "PMIDs 29590090 and 30651352 support the NPRL2/3 GAP "
        "interface and NPRL2 catalytic contribution. Select pairing "
        "before DEPDC5 capture, a bookkeeping order only. Assume "
        "1/(U T) encounters, 2 T pair lifetime without capture "
        "and stable trimers until common turnover. Restrict Rag "
        "hydrolysis to assembled sites in the shared switch."
    )
    nprl2: Stock = reads_amount(U)
    nprl3: Stock = reads_amount(U)
    depdc5: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=capture * nprl2 * nprl3,
                     per_cycle=[move(1, nprl2, pair), spend(1, nprl3)])
    escape = cycle(rate=release * pair, per_cycle=[move(1, pair, nprl2), form(1, nprl3)])
    complete = cycle(rate=capture * pair * depdc5,
                     per_cycle=[move(1, pair, trimer), spend(1, depdc5)], publish_extent=True)


two, three, scaffold, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_nprl2", "free_nprl3", "free_depdc5", "nprl2_nprl3",
))
parts: tuple[Component, ...] = (
    GatorAssembly(nprl2=two, nprl3=three, depdc5=scaffold, pair=pair, trimer=gator1),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
