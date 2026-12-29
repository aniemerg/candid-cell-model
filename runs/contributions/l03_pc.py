"""P11498 RHEA:20844. Human PC structural work, Molecular Cell
82:4116 (2022), supports acetyl-CoA stabilization of a competent
state. Count biotin sites on preassembled matrix tetramers.
Assume permissive partner occupancy across subunits. Each new
site competes with PCCA for HLCS-bound biotinyl-AMP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_hlcs import active as hlcs, bound
from runs.contributions.l03_pdk4 import substrate, acetyl_coa, oxaloacetate
from runs.contributions.l03_rars2 import amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_propionyl import bicarbonate
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyruvateCarboxylation(Component):
    source = (
        "Borrow PCCA unit ligation rate. Use 1 U half-response for "
        "retained acetyl-CoA and ATP. Select activated flux only, "
        "assume Mg replete and buffer protons. At saturating inputs "
        "use one T per half-step at unit bicarbonate or pyruvate."
    )
    ligase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(
        rate=activity * loaded * apo,
        per_cycle=[move(1, loaded, ligase), move(1, apo, resting), form(1, amp)],
    )
    prime = cycle(
        rate=activity * resting * base * activator / (1 * U + activator) * atp / (1 * U + atp),
        per_cycle=[move(1, resting, charged), spend(1, base), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=activity * charged * pyruvate,
        per_cycle=[move(1, charged, resting), move(1, pyruvate, product)], publish_extent=True,
    )


apo = cell.stock(matrix, "apo_pc_sites", U)
resting = cell.stock(matrix, "biotin_pc_sites", U)
charged = cell.stock(matrix, "carboxybiotin_pc_sites", U)
route = PyruvateCarboxylation(ligase=hlcs, loaded=bound, apo=apo, resting=resting,
                               charged=charged, pyruvate=substrate, base=bicarbonate,
                               activator=acetyl_coa, product=oxaloacetate, atp=atp_m, adp=adp_m,
                               pi=phosphate, amp=amp)
# PMID 29449567 row 3277 human nondividing hepatocytes mean of
# 143.357 and 153.909 h, resting site proxy assuming 10 min/T.
loss = 0.693147 / (148.633 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=bound).named("hlcs_biotin_access"),
    Access(pool=resting).named("biotin_pc_access"),
    degradation(resting, loss, source="Retire resting PC with bound biotin. Closed cohort."),
)
# Compare citrate synthase input with equal matrix pyruvate and
# increasing holo sites. Bicarbonate used = charged gain + OAA made.
start: dict[Stock, Quantity] = {apo: 0 * U, resting: 0 * U, charged: 0 * U}
