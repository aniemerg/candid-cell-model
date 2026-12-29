"""P33402 RHEA:13665. PMID 9742221 observed alpha2-beta1 in
human placenta and characterized heme and NO responses in isolated
enzyme. Assume alpha1-like effective rates and PPi sensitivity.
No basal catalysis from the unliganded cohort. Compare GTP remaining
for eIF2B and alpha1 assembly at matched free heme-beta1 and NO.

One GTP gives one cGMP and one PPi. Include both alpha partners
when counting beta1. Bound NO and beta1 leave with retired active
complexes. Exclude l10_cyclase preassembled inflow from the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_gucy1a1 import SolubleCyclaseAssembly, beta, nitric_oxide
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, cgmp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaTwoAssembly(SolubleCyclaseAssembly):
    source = "PMID 9742221. Assume alpha1 unit association and 2 T unliganded lifetime. Bind one NO."


class AlphaTwoCyclase(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    cyclize = cycle(rate=turnover * enzyme * donor / (1 + inhibition * ppi),
                    per_cycle=[move(1, donor, cyclic), form(1, ppi)], publish_extent=True)


alpha, resting, active = (
    cell.stock(cytosol, key, U) for key in ("free_gucy1a2", "unliganded_sgc_a2b1", "active_sgc_a2b1")
)
parts: tuple[Component, ...] = (
    AlphaTwoAssembly(alpha=alpha, beta=beta, resting=resting, ligand=nitric_oxide, activated=active),
    AlphaTwoCyclase(enzyme=active, donor=gtp, cyclic=cgmp, ppi=ppi),
    Access(pool=beta).named("heme_gucy1b1_access"),
    Access(pool=resting).named("resting_sgc_a2b1_access"),
    Access(pool=alpha).named("gucy1a2_access"),
    synthesis(alpha, 0 * U / T, source="Optional soluble alpha2 input."),
    *(degradation(s, 0.1 / T, source="Borrow active alpha1-beta1 lifetime.") for s in (alpha, active)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, resting, active)}
