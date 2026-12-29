"""SUV39H2 can supply and use the K9me2 pool contested by KDM3A.

R-HSA-4827382 describes the final transfer, K10 before initiator
removal. PMID 25459750 reports preference for unmodified H3K9 and
processive first and second methylation by human SUV39H2 SET domain.
Represent that limit with retained mono substrate, followed by free
dimethyl product and a separate third encounter. Add direct loading
of exposed me1 supplied by SETDB1 or KDM3A. Existing SETDB2 and STK38-SUV39H1 routes remain
distinct. Do not assign trimethylation to CAF1-associated SETDB1.

Compare 0 vs 0.5 U SUV39H2 at fixed shared SAM and initial K9me2.
Track HP1 occupancy and competing K9ac. With little SAM, an incomplete
pair can trap both enzyme and site. Count retained as one of each
plus one methyl equivalent. Each step exchanges one SAM for one SAH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l02_kdm3a import me1
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.contributions.l07_setdb2 import me2, me3
from runs.nuclear_inventory import cell, nucleus


class ProcessiveK9(Component):
    source = (
        "PMID 25459750 and R-HSA-4827382. Borrow the SETDB2 rate for "
        "entry. Assume a threefold lower final encounter coefficient to "
        "encode preference, and 1/T completion at 1 U SAM. These ratios "
        "are illustrative. Retained enzyme is protected from turnover."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    first = parameter(0.3 / (U * U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    third = parameter(0.1 / (U * U * T), nonnegative=True)
    initiate = cycle(
        rate=first * enzyme * free * donor,
        per_cycle=[spend(1, enzyme), spend(1, free), spend(1, donor), form(1, retained), form(1, spent)],
        publish_extent=True,
    )
    complete = cycle(
        rate=second * retained * donor,
        per_cycle=[spend(1, retained), spend(1, donor), form(1, enzyme), form(1, di), form(1, spent)],
        publish_extent=True,
    )
    finish = cycle(
        rate=third * enzyme * di * donor,
        per_cycle=[spend(1, di), spend(1, donor), form(1, tri), form(1, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_suv39h2", U)
retained = cell.stock(nucleus, "suv39h2_h3k9me1", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, retained: 0 * U}
writer = ProcessiveK9(
    enzyme=enzyme, free=k9_free, retained=retained, di=me2, tri=me3, donor=sam, spent=sah,
)
parts: tuple[Component, ...] = (
    writer, RemodelerAccess(pool=enzyme).named("suv39h2_access"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional nuclear SUV39H2 cohort."),
    pt.degradation(enzyme, 0.05 / T, source="Borrow 20 T free SUV39H1 lifetime."),
)


class MonoCapture(Component):
    source = (
        "Q9H5I1 RHEA:60284, PMID 25459750. For pre-existing me1 assume "
        "a slower encounter than me0 at 1 U SAM, 0.1/(U T), and the same "
        "retained intermediate. Assume commitment after capture. Compare "
        "the soluble SETDB1 pulse with this entry on or off. Each capture "
        "moves one free K9me1 and SUV39H2 into retained. The existing "
        "completion cycle spends one SAM and restores enzyme. Compare "
        "me2 for G9a recruitment or SETDB2 removal from this pool."
    )
    free: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(0.1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=binding * free * available,
        per_cycle=[spend(1, free), spend(1, available), form(1, complexed)],
        publish_extent=True,
    )


loading = MonoCapture(free=enzyme, available=me1, complexed=retained)
parts += (loading,)
