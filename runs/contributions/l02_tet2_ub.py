"""Q6N021, PMID 25557551. Select one human DCAF1:CRL4A-mediated
TET2 monoubiquitylation. Model enhanced chromatin recruitment as
a limiting case where only the marked fraction of this additional
iron-loaded cohort captures maintained CpG. Resolve first oxidation
on this branch and release hmC to the existing distributive pool.
No degradation signal inferred from this modification.

Substitute soluble TET2 for a fraction of the existing active pulse.
At matched CUL4A compare MEIS2 turnover and MeCP2 allocation across
DCAF1 inputs. Soluble + marked + bound conserves the new TET2 cohort.
Each marked or bound enzyme retains one donor equivalent. Include
bound in methylated dyad totals and debit one oxygen and one
2-oxoglutarate per hydroxylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_tet2 as tet
from runs.contributions.l09_crbn import Assembly, cul4a, ddb1
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DcafAssembly(Assembly):
    source = "Assume one DCAF1 per DDB1:CUL4A-RBX1 unit, using nuclear CRBN assembly kinetics."


class TetRecruitment(Component):
    source = (
        "One precharged nuclear donor package per transfer, E2 unspecified. "
        "Assume 1 T unit transfer and DNA capture and 2 T escape. Borrow "
        "TET2 0.3/T first oxidation at unit cosubstrates after recruitment. "
        "No intrinsic catalytic gain assumed. Ignore deubiquitylation over pulse."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    dyad: Stock = reads_amount(U)
    hm: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succ: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    oxidation = parameter(0.3 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * donor * soluble,
                per_cycle=[move(1, soluble, marked), spend(1, donor)], publish_extent=True)
    bind = cycle(rate=capture * marked * dyad,
                 per_cycle=[move(1, marked, bound), spend(1, dyad)])
    escape = cycle(rate=release * bound, per_cycle=[move(1, bound, marked), form(1, dyad)])
    oxidize = cycle(rate=oxidation * bound * keto * oxygen,
                    per_cycle=[move(1, bound, marked), form(1, hm), move(1, keto, succ),
                               spend(1, oxygen), form(1, gas)], publish_extent=True)


receptor, ligase, soluble, marked, bound = states = tuple(cell.stock(nucleus, name, U) for name in (
    "free_dcaf1", "crl4a_dcaf1", "soluble_tet2", "monoubiquitylated_tet2", "ub_tet2_maintained_cpg",
))
parts: tuple[Component, ...] = (
    DcafAssembly(scaffold=cul4a, adaptor=ddb1, receptor=receptor, active=ligase),
    TetRecruitment(ligase=ligase, donor=nuclear_donor, soluble=soluble, marked=marked,
                   bound=bound, dyad=tet.full, hm=tet.hydroxy, oxygen=tet.oxygen,
                   keto=tet.keto, succ=tet.succinate, gas=tet.gas),
    Access(pool=bound).named("tet2_cpg_release"),
    synthesis(receptor, 0 * U/T, source="Optional nuclear DCAF1 supply."),
    degradation(ligase, 0.1/T, source="Retire assembled sets as in CRBN."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=receptor).named("bl_l02_tet2_ub_receptor_access"),
)
