"""R-HSA-5679255, PMIDs 20505359 and 24954904, mammalian
starvation-induced phagophores. WIPI2 recognizes patch PI3P before
binding ATG16L1. Only the l09_pi3p route requires this explicit step.
Externally supplied preclustered cargo keeps its prior shortcut.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_atg9b import pc
from runs.contributions.l09_pi3p import waiting, incorporated
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PatchRecruitment(Component):
    source = (
        "Count one WIPI2 and one ligase unit per loaded patch. "
        "Borrow unit encounters and 2 T residence from l09_beclin. "
        "Use l09_phagophore unit-input lipidation after recruitment, "
        "releasing both partners on lipidation. Each patch carries one "
        "PI3P equivalent, counted as incorporated before closure."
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
    extended: Stock = reads_amount(U)
    incorporated_pc: Stock = reads_amount(U)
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
    # The extended complex retains both partners until transfer. Give
    # twice the unit encounter rate to twice the assumed accessible area.
    extended_transfer = cycle(
        rate=2 * transfer * extended * charged * lipid,
        per_cycle=[spend(1, extended), spend(1, charged), spend(1, lipid),
                   form(1, ligase), form(1, wipi), form(1, carrier),
                   form(1, released), form(1, retained), form(1, incorporated_pc)])
    lipidate = cycle(rate=transfer * assembled * charged * lipid,
                 per_cycle=[spend(1, assembled), spend(1, charged), spend(1, lipid),
                            form(1, ligase), form(1, wipi), form(1, carrier),
                            form(1, released), form(1, retained)])


class Extension(Component):
    source = (
        "R-HSA-5682385. Use PI3P as in the VPS34 pathway. PMID 30952800 "
        "supports ATG2A lipid transfer in vitro. Assume transferred PC "
        "can extend a recruited patch before LC3 conjugation. Count one "
        "PC tracer per supplemental patch area, retained in membranes. "
        "Allow basal lipidation on pre-existing membrane. Choose 1/(U T) "
        "for extension to compete with lipidation at unit pools."
    )
    initial: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    growth = parameter(1 / (U * T), nonnegative=True)
    expand = cycle(rate=growth * initial * pc,
                   per_cycle=[spend(1, initial), spend(1, pc), form(1, extended)],
                   publish_extent=True)


wipi = cell.stock(cytosol, "available_wipi2", U)
docked = cell.stock(cytosol, "wipi2_pi3p_patch", U)
assembled = cell.stock(cytosol, "wipi2_atg16l1_ligase_patch", U)
extended = cell.stock(cytosol, "pc_extended_wipi2_patch", U)
incorporated_pc = cell.stock(cytosol, "incorporated_autophagic_pc", U)
parts: tuple[Component, ...] = (
    PatchRecruitment(wipi=wipi, patch=waiting, docked=docked, ligase=ph.active,
                     assembled=assembled, charged=ph.charged, lipid=ph.lipid,
                     extended=extended, incorporated_pc=incorporated_pc,
                     carrier=ph.rim, released=ph.atg3, retained=incorporated),
    Extension(initial=assembled, pc=pc, extended=extended),
    Access(pool=docked).named("wipi2_patch_access"),
    Access(pool=assembled).named("wipi2_ligase_access"),
    Access(pool=ph.active).named("atg16l1_ligase_access"),
)
# Assume a stable unit scaffold cohort over the pulse, matching initial ligase.
start: dict[Stock, Quantity] = {extended: 0 * U, incorporated_pc: 0 * U, wipi: 1 * U, docked: 0 * U, assembled: 0 * U}
