"""Q9H4B0 RHEA:37059, PMID 29760464. Human mitochondrial
t6A37 reconstitution and HEK293T data support YRDC and OSGEPL1
dependence. Choose mt-tRNA Thr. Track a separate pre-A37 cohort
before C32 methylation and charging, an assumed processing order.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mettl8 import thr, bare
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l10_propionyl import bicarbonate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixDonorProduction(Component):
    source = (
        "R-HSA-9611197. PMID 29760464 reports 31 mM apparent CO2/"
        "bicarbonate Km in reconstituted t6A formation. Assign this "
        "coupled midpoint to YRDC as a proxy. Assume 10 mM/U locally, "
        "rapid CO2 exchange and dilute Thr and ATP. Normalize to the "
        "cytosolic YRDC law at unit inputs with buffered water and H+."
    )
    enzyme: Stock = reads_amount(U)
    thr: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    midpoint = parameter(3.1 * U, within=(0.001, 1000))
    activity = parameter(4.1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * enzyme * thr * atp * base / (midpoint + base),
        per_cycle=[spend(1, thr), spend(1, base), move(1, atp, activated), form(1, ppi)],
        publish_extent=True,
    )


class CarbamoylTransfer(Component):
    source = (
        "Assume stable TC-AMP during a short pulse, buffered water "
        "and protons. Borrow unit-input 1/T transfer from donor "
        "activation. No inference of matrix concentrations from medium."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * substrate,
        per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True,
    )


yrdc = cell.stock(matrix, "active_yrdc", U)
active = cell.stock(matrix, "active_osgepl1", U)
donor = cell.stock(matrix, "tc_amp", U)
early = cell.stock(matrix, "trna_thr_before_t6a37", U)
production = MatrixDonorProduction(enzyme=yrdc, thr=thr, base=bicarbonate, atp=atp_m,
                             activated=donor, ppi=ppi).named("matrix_tc_amp")
route = CarbamoylTransfer(enzyme=active, donor=donor, substrate=early, product=bare, released=amp)
parts: tuple[Component, ...] = (
    production, route, Access(pool=thr).named("matrix_thr_access"),
    *(part for enzyme in (yrdc, active) for part in (
        synthesis(enzyme, 0.025 * U / T, source="Assume balanced import at cytosolic YRDC scale."),
        degradation(enzyme, 0.1 / T, source="Borrow cytosolic YRDC 10 T lifetime."),
    )),
)
# Vary bicarbonate at fixed early RNA. Compare TARS2 loading.
# Donor remaining plus A37 transfer counts bicarbonate used. Each addition
# costs one Thr before the next Thr is available for aminoacylation.
start: dict[Stock, Quantity] = {yrdc: 0.25 * U, active: 0.25 * U, donor: 0 * U, early: 0 * U}


# OSGEPL1 (UniProt Q9H4B0, RHEA:37059) supplies the matrix pool read by CarbamoylTransfer.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "OSGEPL1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
