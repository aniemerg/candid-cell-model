"""R-HSA-9861631, P48163. Count the shared mature ME1 pool in
tetramers. PMID 31735643 links K337 acetylation to dimerization
and activity. Start with assembly-competent chains without inferring
a modifying enzyme or declaring the dimer catalytically silent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_me1 as me
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Me1Assembly(Component):
    source = (
        "Assume two sequential pairings at the matrix aldolase "
        "assembly scale, one U/T per two U of reactant. Ignore "
        "dissociation and free-chain turnover over this pulse."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    k = parameter(0.25 / (U * T), nonnegative=True)
    pair = cycle(rate=k * monomer * monomer,
                 per_cycle=[spend(2, monomer), form(1, dimer)])
    assemble = cycle(rate=k * dimer * dimer,
                     per_cycle=[spend(2, dimer), form(1, tetramer)], publish_extent=True)


monomer = cell.stock(cytosol, "me1_assembly_competent_monomer", U)
dimer = cell.stock(cytosol, "me1_active_dimer", U)
parts: tuple[Component, ...] = (
    Me1Assembly(monomer=monomer, dimer=dimer, tetramer=me.active),
    # Assume equal activity per chain in malate oxidation. Reserve
    # the less characterized direct OAA reaction for tetramers.
    me.MalicDecarboxylation(enzyme=dimer, malate=me.malate_c, oxidized=me.nadp,
                            keto=me.pyruvate, carbon=me.gas, reduced=me.nadph,
                            turnover=0.5 / T).named("me1_dimer_turnover"),
)
# At fixed chain input compare delayed tetramerization with rapid
# assembly. Track malate competition with citrate export and OAA
# availability to PCK1. Count monomer + 2*dimer + 4*active after
# allowing for basal tetramer supply and loss.
start: dict[Stock, Quantity] = {monomer: 0 * U, dimer: 0 * U}
