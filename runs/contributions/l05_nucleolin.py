"""P19338 Q9BRS2, PMID 21081503. Human RIOK1 competes with
pICln for PRMT5 and recruits nucleolin for symmetric dimethylation.
Follow a cytosolic nucleolin pulse before nuclear reentry. Model
one representative arginine with two successive SAM transfers.

Resolve one RIOK1-dependent recruitment per methylosome. Assume
mutual exclusion for this whole productive interval. Count the
displaced CPX-696 pICln set as locally reserved until RIOK1 leaves,
with rapid rebinding. Neither wholesale displacement stoichiometry
nor obligatory processivity is established. No RIOK1 kinase cost.
At matched enzyme inputs compare NOB1 cleavage and SmD1 modification
across nucleolin pulses. Both intermediates hold one nucleolin,
one RIOK1 and one PRMT5 complex equivalent. Count one SAH for the
mono intermediate and two for each completed nucleolin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_prmt5 as p
from runs.contributions.l05_riok1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NucleolinRecruitment(Component):
    source = (
        "Assume 1 T recruitment at unit partners. Each engaged enzyme "
        "modifies at 1/T with 4 U SAM matching SmD1 at unit enzyme."
    )
    kinase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * kinase * enzyme * cargo,
                    per_cycle=[move(1, cargo, held), spend(1, kinase), spend(1, enzyme)])
    prime = cycle(rate=transfer * held * sam,
                  per_cycle=[move(1, held, mono), move(1, sam, sah)])
    finish = cycle(rate=transfer * mono * sam,
                   per_cycle=[move(1, mono, di), move(1, sam, sah), form(1, kinase), form(1, enzyme)],
                   publish_extent=True)


cargo, held, mono, di = (cell.stock(cytosol, name, U) for name in (
    "available_nucleolin", "riok1_prmt5_nucleolin", "riok1_prmt5_nucleolin_mma", "nucleolin_sdma",
))
parts: tuple[Component, ...] = (
    NucleolinRecruitment(kinase=active, enzyme=p.enzyme, cargo=cargo, held=held, mono=mono,
                         di=di, sam=p.pool.sam, sah=p.pool.sah),
    Access(pool=p.enzyme).named("clns1a_prmt5_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, held, mono, di)}
