"""An optional liver-associated guide competes for cytosolic AGO2.

Q6PIY7 RHEA:11332. PMID 23200856 Fig 2A measured about 54 versus
30 hours for monoadenylated versus unmodified miR-122 in fibroblasts.
Borrow only the ratio for effective loaded guide residence, assuming
AGO-bound loss dominates after rapid loading. No hours-to-T conversion
or endogenous hepatic expression in the reference cell. Assume free
mature guides accessible to TENT2 before capture and equal AGO affinity.
Each modified guide retains one ATP-derived adenylate through loading
and into the retired RNA pool. Count both occupied forms in AGO2 totals.
In a shared pulse monitor miR-26 loading and CDC6 message availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_ago2 as ago, l05_dtd1 as products, l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GuideAdenylation(Component):
    source = (
        "Q6PIY7. Assume transfer competes equally with AGO2 loading at "
        "unit enzyme, ATP and AGO2. Borrow 3/T access from GuideCompetition."
    )
    enzyme: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    ago2: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    retired_a: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    availability = share(guide, capacity=ceiling * guide, grant=proportional)
    add = cycle(
        rate=activity * enzyme * guide * atp,
        per_cycle=[spend(1, guide), spend(1, atp), form(1, tailed), form(1, ppi)],
        publish_extent=True,
    )
    load = cycle(rate=ago.reaction.binding * guide * ago2,
                 per_cycle=[spend(1, guide), spend(1, ago2), form(1, plain)])
    load_a = cycle(rate=ago.reaction.binding * tailed * ago2,
                   per_cycle=[spend(1, tailed), spend(1, ago2), form(1, marked)])
    release = cycle(rate=ago.reaction.turnover * plain,
                    per_cycle=[spend(1, plain), form(1, ago2), form(1, retired)])
    release_a = cycle(rate=ago.reaction.turnover * marked / 1.8,
                      per_cycle=[spend(1, marked), form(1, ago2), form(1, retired_a)])


active = cell.stock(cytosol, "active_tent2", U)
guide = cell.stock(cytosol, "mir122", U)
tailed = cell.stock(cytosol, "mir122_mono_a", U)
plain = cell.stock(cytosol, "ago2_mir122", U)
marked = cell.stock(cytosol, "ago2_mir122_mono_a", U)
retired = cell.stock(cytosol, "retired_mir122", U)
retired_a = cell.stock(cytosol, "retired_mir122_mono_a", U)
# Newly supplied TENT2 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_tent2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as tent2_location
from runs.nuclear_inventory import cell as tent2_inventory
from runs.contributions.l09_turnover import Access as tent2_access
tent2_unloaded = tent2_inventory.stock(tent2_location, "tent2_unloaded", U)
tent2_retirement = 0.1 / T

# TENT2 (UniProt Q6PIY7, RHEA:11332) supplies the cytosol pool read by GuideAdenylation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "TENT2", tent2_unloaded, 0.1 * U / T,
    source='Assume balanced cytosolic supply.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    GuideAdenylation(enzyme=active, guide=guide, tailed=tailed, ago2=ago.ago2, plain=plain,
                     marked=marked, retired=retired, retired_a=retired_a,
                     atp=energy.atp_c, ppi=products.ppi),
    *expression_birth.parts,
    degradation(tent2_unloaded, tent2_retirement, source="Borrow TENT4A 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, guide: 0 * U, tailed: 0 * U, plain: 0 * U,
    marked: 0 * U, retired: 0 * U, retired_a: 0 * U,
}
start.update(expression_birth.start)
start[tent2_unloaded] = 0 * U
parts = (*parts,
    tent2_access(pool=tent2_unloaded).named("bl_tent2_unloaded_access"),
)
