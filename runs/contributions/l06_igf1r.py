"""Conditional local IGF1 response. Follow shared IRS1-PI3K, AKT and
4E-BP1 release with nutrient-ready Rags. Count each liganded receptor
with extracellular IGF1 in the SYT10 balance. No direct ligand catalysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_syt10 import released
from runs.contributions.l01_tns2 import bare, marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IgfReceptorSignal(Component):
    source = (
        "OmniPath PMID 28178522 IGF1 stimulus. PMC2717875 mouse mammary "
        "epithelial IRS1 Tyr612 response extrapolated to human SYT10 "
        "context only if receptors and ligand coexist. Assume one IGF1 "
        "per preassembled receptor and one effective autophosphorylation "
        "per active receptor. Borrow 1/T unit-input encounters from TNS2 "
        "branch, 2 T preactivation residence and closed receptor pulse."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * ligand * receptor, per_cycle=[spend(1, ligand), move(1, receptor, bound)])
    release = cycle(rate=off * bound, per_cycle=[form(1, ligand), move(1, bound, receptor)])
    activate = cycle(rate=activation * bound * atp, per_cycle=[move(1, bound, active), move(1, atp, adp)])
    signal = cycle(rate=activity * active * target * atp,
                   per_cycle=[move(1, target, product), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "surface_igf1r", U)
bound = cell.stock(cytosol, "igf1_bound_igf1r", U)
active = cell.stock(cytosol, "active_igf1_igf1r", U)
parts: tuple[Component, ...] = (
    IgfReceptorSignal(ligand=released, receptor=free, bound=bound, active=active,
                      target=bare, product=marked, atp=atp_c, adp=adp_c),
    # Owner policy: IRS2 docking (l06_igf1r_irs2) and the GRB10 mask (l06_gigyf1) both take active receptor.
    Access(pool=active).named("active_igf1_igf1r_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, active: 0 * U}
