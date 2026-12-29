"""Optional retinol pulse competes with PITPNA for ER phosphatidylcholine.

Provide retinol and l01_pitpna.er_pc. Vary apo-RBP1 at equal total
retinol. Follow free + bound + ester and apo + bound over this closed
carrier interval. Immediate capture can deliver retinol to LRAT, but
excess apo-RBP1 inhibits the bound route. Keep the 2-acyl LPC product
distinct from PNPLA6's 1-acyl substrate until acyl migration is modeled.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RetinolHandoff(Component):
    source = (
        "R03 P09455 row 147189 (IDA), O95237 row 85163 (IDA), "
        "RHEA:17469. PMC2587144 Fig 4A, LRAT/CHO microsomes: more than "
        "60% inhibition at equal apo and holo RBP1 with 2 micromolar holo. "
        "Approximate by a threefold reduction at 1 U apo, without mapping "
        "U to concentration. Assume stable RBP1, reversible binding faster "
        "than release, and a weaker parallel free-retinol route. Borrow "
        "one-T unit-input acyl transfer from the lipid turnover scenario. "
        "Allow up to three pools per T before allocation limits."
    )
    apo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    lpc: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    direct = parameter(0.25 / (U * U * T), nonnegative=True)
    handoff = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(2 / U, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(pc, capacity=ceiling * pc, grant=proportional)
    free_access = share(free, capacity=ceiling * free, grant=proportional)
    bound_access = share(bound, capacity=ceiling * bound, grant=proportional)
    # Ester is drawn by RPE65 and by chylomicron export in l11_cm_retinyl.
    ester_access = share(ester, capacity=ceiling * ester, grant=proportional)
    bind = cycle(rate=binding * apo * free, per_cycle=[spend(1, apo), spend(1, free), form(1, bound)])
    dissociate = cycle(rate=release * bound, per_cycle=[spend(1, bound), form(1, apo), form(1, free)])
    esterify = cycle(
        rate=handoff * enzyme * pc * bound / (1 + inhibition * apo),
        per_cycle=[spend(1, pc), spend(1, bound), form(1, apo), form(1, lpc), form(1, ester)],
        publish_extent=True,
    )
    unassisted = cycle(
        rate=direct * enzyme * pc * free,
        per_cycle=[spend(1, pc), spend(1, free), form(1, lpc), form(1, ester)],
        publish_extent=True,
    )


apo = cell.stock(cytosol, "apo_rbp1", U)
retinol = cell.stock(cytosol, "all_trans_retinol", U)
bound = cell.stock(cytosol, "retinol_rbp1", U)
lrat = cell.stock(cytosol, "er_active_lrat", U)
lpc = cell.stock(cytosol, "er_2_acyl_lpc", U)
ester = cell.stock(cytosol, "retinyl_ester", U)
storage = RetinolHandoff(apo=apo, free=retinol, bound=bound, enzyme=lrat, pc=er_pc, lpc=lpc, ester=ester)
supply = synthesis(lrat, 0.1 * U / T, source="Assume balanced ER delivery at 1 U.")
loss = degradation(lrat, 0.1 / T, source="Assume lifetime ten times a unit transfer.")
# The 2-acyl LPC declared here is drawn by the migration to the 1-acyl pool in
# l01_lpc and, since R-HSA-1482612 was wired, by the lysophospholipase in
# l10_lpc_sn2_hydrolysis, so the pool is contested and needs the one policy it
# lacked. It lives here, where the stock is declared.
parts: tuple[Component, ...] = (storage, supply, loss,
                                Access(pool=lpc).named("er_2_acyl_lpc_access"))
start: dict[Stock, Quantity] = {
    apo: 1 * U, retinol: 0 * U, bound: 0 * U, lrat: 1 * U, lpc: 0 * U, ester: 0 * U,
}
