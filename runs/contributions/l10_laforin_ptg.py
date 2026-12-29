"""R-HSA-3781001. Laforin dimers dock on PTG held at the GYG1 primer.

At equal PTG and malin compare glucan repair in l01_laforin and PTG
tagging as free laforin varies. PTG on the branched GYG1 primer of
l09_ptg_gyg1 is the scaffold. A docked unit takes one laforin dimer out
of the free pool, so less is left to release phosphate from
phosphorylated glycogen and for the GYG2 contact in l09_malin_laforin.
Malin then tags the PTG of a docked unit. That returns the dimer and
the primer and sends PTG to the existing proteasome route in
l09_nhlrc1, at the cost of one ubiquitin donor package. Each docked
unit counts one laforin dimer, one PTG, one GYG1 and eleven residues.

The direct transfer in l09_ptg_gyg1 stands for contact by preassembled
malin-laforin. This route adds free laforin as the limiting partner.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_laforin import active as laforin
from runs.contributions.l09_nhlrc1 import donor, ligase, tagged
from runs.contributions.l09_ptg_gyg1 import held
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glycogen_branch import seven
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldDocking(Component):
    source = (
        "Reactome R-HSA-3781001, O95278 with Q9UQK1 and P46976. Worby "
        "et al. 2008 J Biol Chem 283:4069 (PMID 18070875), cultured "
        "cells and in vitro: PTG binds laforin, malin ubiquitinates "
        "PTG in a laforin-dependent manner and targets it to the "
        "proteasome, and malin with laforin abolishes PTG-stimulated "
        "glycogen accumulation. No affinity or rate is given. "
        "Borrowed: the l09_ptg_gyg1 1 T encounter and 2 T residence, "
        "and its 1/(U² T) transfer with one donor package. "
        "Assumed: one dimer per PTG, malin is read from the existing "
        "ligase stock and retained, the dimer leaves intact on "
        "tagging, and a docked dimer does no glucan repair."
    )
    laforin: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    malin: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * laforin * scaffold,
                 per_cycle=[move(1, scaffold, docked), spend(1, laforin)], publish_extent=True)
    undock = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, scaffold), form(1, laforin)])
    tag = cycle(rate=transfer * malin * docked * donor,
                per_cycle=[move(1, docked, granule), form(1, laforin), form(1, tagged), spend(1, donor)],
                publish_extent=True)


docked = cell.stock(cytosol, "laforin_gyg1_g4g7_ptg", U)
parts: tuple[Component, ...] = (
    ScaffoldDocking(laforin=laforin, scaffold=held, docked=docked, malin=ligase, donor=donor,
                    granule=seven, tagged=tagged).named("l10_laforin_ptg_gyg1_docking"),
    Access(pool=docked).named("l10_laforin_ptg_gyg1_access"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
