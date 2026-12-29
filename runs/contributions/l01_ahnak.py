"""A membrane scaffold competes for the CAPN3-accessible AHNAK pool.

Q09666, PMID 22940583. The 3.5 angstrom structure shows one AHNAK
C-terminal segment per S100A10–annexin A2 heterotetramer. Reported
peptide affinity about 30 nM cannot calibrate full-length binding
without a U-to-concentration mapping. Use an optional preassembled
muscle cohort distinct from external and junctional annexin.
Compare CAPN3 cleavage and dysferlin capture at constant calcium
as tetramer input changes. Count the occupied pool as one AHNAK,
two ANXA2 and two S100A10. Include fragments in the AHNAK balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_capn3 import intact, scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnnexinDock(Component):
    source = (
        "Model one accessible segment per intact AHNAK. Assume a "
        "separate membrane patch requiring release before protease "
        "or dysferlin access, without asserting site overlap. Borrow "
        "dysferlin association, assume a 4 T mean stay. Ignore protein "
        "replacement during redistribution, without mapping liver half-lives."
    )
    client: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=scaffold.binding * client * tetramer,
                 per_cycle=[move(1, tetramer, occupied), spend(1, client)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, tetramer), form(1, client)])


tetramer = cell.stock(cytosol, "muscle_s100a10_anxa2_tetramer", U)
occupied = cell.stock(cytosol, "s100a10_anxa2_ahnak", U)
parts: tuple[Component, ...] = (AnnexinDock(client=intact, tetramer=tetramer, occupied=occupied),)
start: dict[Stock, Quantity] = {tetramer: 0 * U, occupied: 0 * U}
