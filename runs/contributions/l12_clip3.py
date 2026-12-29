"""Q96DZ5. PMID 19139280 reports CAP-Gly-dependent Akt association
and increased AS160 phosphorylation in adipocytes. Model membrane
residence of active AKT2 during a GLUT4 pulse. Select this isoform
as in l11_akt2_as160. No microtubule dependence inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_akt2_as160 import encounter
from runs.contributions.l11_as160 import local
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AktLocalization(Component):
    source = (
        "Assume one kinase per palmitoylated CLIP3, 1 T capture at "
        "unit abundance and 2 T residence as for AS160. Assume local "
        "concentration doubles encounter frequency at equal substrate. "
        "Release CLIP3 at handoff. Keep six ATP transfers, return of "
        "AKT2 and escape in l11_akt2_as160, free turnover in l11_c2cd5."
    )
    linker: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * linker * kinase,
                 per_cycle=[move(1, kinase, localized), spend(1, linker)])
    leave = cycle(rate=off * localized,
                  per_cycle=[move(1, localized, kinase), form(1, linker)])
    present = cycle(rate=delivery * localized * substrate,
                    per_cycle=[move(1, localized, engaged), spend(1, substrate), form(1, linker)],
                    publish_extent=True)


free = cell.stock(cytosol, "membrane_clip3", U)
held = cell.stock(cytosol, "membrane_clip3_akt2", U)
parts: tuple[Component, ...] = (
    AktLocalization(linker=free, kinase=akt2, localized=held, substrate=local, engaged=encounter),
    Access(pool=held).named("clip3_akt2_access"),
)
# Compare AS160 and C2CD5 marking across linker inputs. Count held
# and encounter in the same kinase balance along with free and loss.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
