"""Antizyme hands ODC to the proteasome without a ubiquitin chain.

R-HSA-353125 (Reactome release 99, Regulation of ornithine decarboxylase):
the 26S proteasome degrades the ODC holoenzyme complex, with OAZ1, OAZ2 or
OAZ3 as the antizyme input and output, citing PMID 12660156 and PMID
26443277. The antizyme is the classic case of ubiquitin-independent
proteasomal targeting: it binds ODC, exposes its degron, and comes back out
to act again.

l10_odc1 keeps the active ODC1 dimer that turns ornithine into putrescine
and gives it a first-order loss that lumped this route. Make it explicit: an
antizyme cohort binds a dimer reversibly, the complex is committed to the
free proteasome capacity of l09_turnover, and the antizyme is released at
that commitment while the enzyme is digested.

So polyamine synthesis now depends on antizyme amount, the proteasome gains
a client that spends no ubiquitin and no E1 or E2, and one antizyme can
retire many dimers. The cohort starts at zero, so the default cell is
unchanged and the first-order loss in l10_odc1 covers the rest.

The polyamine-dependent +1 frameshift that makes antizyme is translational
and is not modeled, so its supply here is an input rather than a feedback;
that feedback is unresolved, not absent. Reactome lists three antizymes and
this one unit pools them. Compare putrescine and spermidine across antizyme
inputs. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_odc1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AntizymeTargeting(Component):
    source = (
        "R-HSA-353125 with PMIDs 12660156 and 26443277 for the complex, the "
        "ubiquitin-independent route and the return of the antizyme. No rate "
        "is reported. Assume one antizyme per dimer with 1/(U T) binding and "
        "a 2 T residence, the scales this cell uses for such contacts, and "
        "the l09_erad 0.5/(U T) proteasome encounter, with the antizyme "
        "leaving as the enzyme enters. Whether the dimer dissociates to a "
        "monomer first is not resolved: one unit stands for the ODC that "
        "l10_odc1 counts. Antizyme inhibitors are not modeled."
    )
    antizyme: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * antizyme * dimer,
                 per_cycle=[move(1, dimer, held), spend(1, antizyme)], publish_extent=True)
    let_go = cycle(rate=off * held, per_cycle=[move(1, held, dimer), form(1, antizyme)])
    commit = cycle(rate=encounter * held * capacity,
                   per_cycle=[spend(1, held), spend(1, capacity), form(1, occupied),
                              form(1, antizyme)], publish_extent=True)


antizyme = cell.stock(cytosol, "available_antizyme", U)
held = cell.stock(cytosol, "antizyme_odc1", U)
occupied = cell.stock(cytosol, "proteasome_odc1", U)
products = cell.stock(cytosol, "odc1_peptide_equivalents", U)
# The ODC1 dimers keep their declaration, start, policy, supply and other
# loss in l10_odc1, and the proteasome capacity its own in l09_turnover.
parts: tuple[Component, ...] = (
    AntizymeTargeting(antizyme=antizyme, dimer=active, held=held, capacity=free,
                      occupied=occupied).named("l09_antizyme_targets_odc1"),
    Process(bound=occupied, free=free, products=products).named("l09_process_odc1"),
    Access(pool=antizyme).named("l09_available_antizyme_access"),
    Access(pool=held).named("l09_antizyme_odc1_access"),
    synthesis(antizyme, 0 * U / T, source="Optional antizyme cohort; the frameshift that makes it is upstream."),
    degradation(antizyme, 0.1 / T, source="Assume a 10 T lifetime for free antizyme."),
)
# Each held unit counts one ODC dimer and one antizyme, and each occupied
# unit one dimer with one proteasome slot until the peptides are counted.
start: dict[Stock, Quantity] = {s: 0 * U for s in (antizyme, held, occupied, products)}
