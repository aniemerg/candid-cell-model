"""R-HSA-5679255, PMIDs 20505359 and 24954904, mammalian
starvation-induced phagophores. WIPI2 recognizes patch PI3P before
binding ATG16L1. Only the l09_pi3p route requires this explicit step.
Externally supplied preclustered cargo keeps its prior shortcut.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_pi3p import waiting, incorporated
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PatchRecruitment(Component):
    source = (
        "Count one WIPI2 and one ligase unit per loaded patch. "
        "Borrow unit encounters and 2 T residence from l09_beclin. "
        "Use l09_phagophore unit-input lipidation after recruitment, "
        "releasing both partners on closure. Each patch carries one "
        "PI3P equivalent, counted as incorporated after closure."
    )
    wipi: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    locate = cycle(rate=on * patch * wipi,
                   per_cycle=[spend(1, patch), spend(1, wipi), form(1, docked)])
    detach = cycle(rate=off * docked,
                   per_cycle=[spend(1, docked), form(1, patch), form(1, wipi)])
    recruit = cycle(rate=on * docked * ligase,
                    per_cycle=[spend(1, docked), spend(1, ligase), form(1, assembled)])
    release = cycle(rate=off * assembled,
                    per_cycle=[spend(1, assembled), form(1, docked), form(1, ligase)])
    seal = cycle(rate=transfer * assembled * charged * lipid,
                 per_cycle=[spend(1, assembled), spend(1, charged), spend(1, lipid),
                            form(1, ligase), form(1, wipi), form(1, carrier),
                            form(1, released), form(1, retained)])


wipi = cell.stock(cytosol, "available_wipi2", U)
docked = cell.stock(cytosol, "wipi2_pi3p_patch", U)
assembled = cell.stock(cytosol, "wipi2_atg16l1_ligase_patch", U)
parts: tuple[Component, ...] = (
    PatchRecruitment(wipi=wipi, patch=waiting, docked=docked, ligase=ph.active,
                     assembled=assembled, charged=ph.charged, lipid=ph.lipid,
                     carrier=ph.closed, released=ph.atg3, retained=incorporated),
    Access(pool=docked).named("wipi2_patch_access"),
    Access(pool=assembled).named("wipi2_ligase_access"),
    Access(pool=ph.active).named("atg16l1_ligase_access"),
)
# Assume a stable unit scaffold cohort over the pulse, matching initial ligase.
start: dict[Stock, Quantity] = {wipi: 1 * U, docked: 0 * U, assembled: 0 * U}
