"""Supply diferric transferrin with or without TFR2 at fixed TFRC sites.

Holo + both surface complexes + both recycling pools + returned apo
conserves transferrin. Each internalization feeds one two-Fe load into
l01_iron through l09_ferritin.iron. Receptors count binding sites and
are retained across each cycle. Use surface labels within cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_ferritin import iron
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransferrinAccess(Component):
    source = "Assume proportional access to a finite extracellular pulse at twice unit TFRC demand."
    holo: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(holo, capacity=limit * holo, grant=proportional)


holo = cell.stock(cytosol, "external_diferric_transferrin", U)
apo = cell.stock(cytosol, "returned_apotransferrin", U)


def route(name: str, relative: float, available: Stock, bound: Stock, returning: Stock) -> Component:
    class TransferrinCycle(Component):
        source = (
            "Q9UP52 row 762098 IDA. PMID 18083267, receptor-dependent "
            "uptake in CHO cells. doi:10.1111/j.1440-1746.2007.04950.x "
            "summarizes ~25-fold lower binding affinity for TFR2. Borrow "
            "ratio as slower capture with equal off rates. Synthetic TFRC "
            "capture at 1/T per unit ligand and dissociation 0.5/T. Lump "
            "endocytosis, acid release and reduction into one 1 T step, "
            "followed by 1 T recycling. No apo rebinding or pH prediction."
        )
        sites: Stock = reads_amount(U)
        ligand: Stock = reads_amount(U)
        complex_pool: Stock = reads_amount(U)
        internal: Stock = reads_amount(U)
        empty: Stock = reads_amount(U)
        cargo: Stock = reads_amount(U)
        capacity = parameter(2 / T, nonnegative=True)
        choice_limit = share(complex_pool, capacity=capacity * complex_pool, grant=proportional)
        binding = parameter(relative / (U * T), nonnegative=True)
        escape = parameter(0.5 / T, nonnegative=True)
        uptake = parameter(1 / T, nonnegative=True)
        recycling = parameter(1 / T, nonnegative=True)
        bind = cycle(rate=binding * ligand * sites,
                     per_cycle=[spend(1, ligand), spend(1, sites), form(1, complex_pool)])
        release = cycle(rate=escape * complex_pool,
                        per_cycle=[spend(1, complex_pool), form(1, sites), form(1, ligand)])
        unload = cycle(rate=uptake * complex_pool,
                       per_cycle=[spend(1, complex_pool), form(1, internal), form(1, cargo)],
                       publish_extent=True)
        recycle = cycle(rate=recycling * internal,
                        per_cycle=[spend(1, internal), form(1, sites), form(1, empty)])

    return TransferrinCycle(sites=available, ligand=holo, complex_pool=bound,
                            internal=returning, empty=apo, cargo=iron).named(name)


tfrc, bound1, returning1, tfr2, bound2, returning2 = (
    cell.stock(cytosol, receptor + "_" + stage, U)
    for receptor in ("tfrc", "tfr2") for stage in ("available", "diferric", "returning")
)
first = route("tfrc_uptake", 1, tfrc, bound1, returning1)
second = route("tfr2_uptake", 0.04, tfr2, bound2, returning2)
parts: tuple[Component, ...] = (TransferrinAccess(holo=holo), first, second)
start: dict[Stock, Quantity] = {
    holo: 0 * U, apo: 0 * U, tfrc: 1 * U, tfr2: 0 * U,
    bound1: 0 * U, bound2: 0 * U, returning1: 0 * U, returning2: 0 * U,
}
