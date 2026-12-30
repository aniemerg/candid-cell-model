"""Competition for a common matrix TK2 pool before ATP-dependent transfer.

R03 O00142 rows 10680 and 10686 (IDA), GO:0005759. Purified human TK2
(PMC6644362) has biphasic thymidine binding and simpler deoxycytidine
kinetics. Use two equally weighted effective affinity classes for dT,
each competing with dC at a single common dC scale. This approximates
negative cooperativity without assigning fixed physical site classes.
Occupancy shares within each class sum to at most one. ATP availability
then gates both transfers through the same matrix ATP allocation.

Compare matched dT pulses with and without dC. Count dTMP, dCMP and ADP
as products, keeping matrix dTMP separate from cytosolic TYMS output.
End-product feedback is in l10_tk2_feedback. No nucleotide import here.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs import expression_sources
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitochondrialTk2(Component):
    source = (
        "O00142 GO:0004797, GO:0004137. Borrow response shapes only. "
        "Assume a tenfold separation of thymidine scales around 0.3 U "
        "and the same 0.3 U scale for dC. Illustrative turnover 1/T "
        "with half ATP response at one third the reference ATP stock."
    )
    enzyme: Stock = reads_amount(U)
    dt: Stock = reads_amount(U)
    dc: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    dcmp: Stock = reads_amount(U)
    tight = parameter(0.1 * U, within=(0.001, 1000))
    weak = parameter(1 * U, within=(0.001, 1000))
    common = parameter(0.3 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    thymidine = cycle(
        rate=0.5 * turnover * enzyme * atp / (atp + 1 * U) * (
            (dt / tight) / (1 + dt / tight + dc / common)
            + (dt / weak) / (1 + dt / weak + dc / common)
        ),
        per_cycle=[spend(1, dt), spend(1, atp), form(1, dtmp), form(1, adp)],
        publish_extent=True,
    )
    deoxycytidine = cycle(
        rate=0.5 * turnover * enzyme * atp / (atp + 1 * U) * (
            (dc / common) / (1 + dt / tight + dc / common)
            + (dc / common) / (1 + dt / weak + dc / common)
        ),
        per_cycle=[spend(1, dc), spend(1, atp), form(1, dcmp), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_tk2", U)
dt = cell.stock(matrix, "thymidine", U)
dc = cell.stock(matrix, "deoxycytidine", U)
dtmp = cell.stock(matrix, "dtmp", U)
dcmp = cell.stock(matrix, "dcmp", U)
salvage = MitochondrialTk2(
    enzyme=active, dt=dt, dc=dc, atp=atp_m, adp=adp_m, dtmp=dtmp, dcmp=dcmp,
)
supply = synthesis(active, 0.01 * U / T, source="Effective production and import for 0.1 U TK2.")
loss = degradation(active, 0.1 / T, source="Assume slow loss relative to turnover, 10 T lifetime.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (salvage, supply, loss,
    SharedDraw(pool=dcmp).named("mitochondrial_matrix_dcmp_shared_draw"),
    # Loss and the end-product holds of l10_tk2_feedback both draw free TK2.
    SharedDraw(pool=active).named("mitochondrial_matrix_tk2_shared_draw"))
# Explicit nucleoside pulses only. No previously phosphorylated cohort.
start: dict[Stock, Quantity] = {active: 0.1 * U, dt: 0 * U, dc: 0 * U, dtmp: 0 * U, dcmp: 0 * U}


# TK2 (UniProt O00142, RHEA:19129) supplies the matrix pool read by MitochondrialTk2.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TK2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
