"""P54296. PMID 12972258, isolated M-band domains at pH 6.8:
MM-CK Kd about 1 micromolar for M-protein and 50–100 nanomolar for
myomesin. Borrow a 12.5-fold ratio (80 nM reference) without assuming
an intracellular molarity mapping. Restrict to MYOM2-positive muscle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_myom1 import local_atp, local_adp
from runs.contributions.l10_ckm import active, MuscleCreatineBuffer
from runs.contributions.l10_creatine import creatine, phosphocreatine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MProteinRecruitment(Component):
    source = (
        "Assume equal 1/(U T) encounters and assign the full affinity "
        "difference to dissociation relative to 0.2/T for MYOM1. Use "
        "catalytic site equivalents as in l01_myom1. Bound CKM retains "
        "its activity and is protected until release. Hold pH fixed."
    )
    vacant: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(2.5 / T, nonnegative=True)
    dock = cycle(rate=association * enzyme * vacant,
                 per_cycle=[move(1, enzyme, bound), spend(1, vacant)], publish_extent=True)
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, enzyme), form(1, vacant)])


vacant = cell.stock(cytosol, "myom2_ck_capacity", U)
bound = cell.stock(cytosol, "myom2_bound_ck_sites", U)
parts: tuple[Component, ...] = (
    MProteinRecruitment(vacant=vacant, enzyme=active, bound=bound),
    MuscleCreatineBuffer(sites=bound, free=creatine, charged=phosphocreatine,
                         atp=local_atp, adp=local_adp).named("myom2_ckm"),
)
# Exchange MYOM1 for equal MYOM2 capacity and follow M-band ATP.
# Include both bound pools with free CKM. Keep one adenylate exchange.
start: dict[Stock, Quantity] = {vacant: 0 * U, bound: 0 * U}
