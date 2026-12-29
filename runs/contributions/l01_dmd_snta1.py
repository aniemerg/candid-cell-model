"""A direct dystrophin site alongside the single-site DTNA form.

P11532. PMID 7890602 supports direct alpha-syntrophin binding with
human dystrophin fragments. Add one effective DMD site on the existing
DTNA-positive laminin-211 cohort. Test independent access to the two
sites in the intact complex. Compare DTNA-site occupancy and release
of the core as SNTA1 varies. Both new forms retain one each of DAG1
pair, laminin, dystrophin and DTNA. Count two SNTA1 in the double
and one each in the original assembled and direct-only forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dgc_dtna import scaffold, assembled, snta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyntrophinSite(Component):
    source = (
        "Assume identical independent sites at the l02_dgc_dtna "
        "1 T unit encounter and 10 T residence scales. Both sites "
        "must empty before DTNA leaves. Share exits at 2/T."
    )
    available: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    filled: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    capture = cycle(rate=bind * available * partner,
                    per_cycle=[move(1, available, filled), spend(1, partner)])
    release = cycle(rate=off * filled, per_cycle=[move(1, filled, available), form(1, partner)])


direct = cell.stock(cytosol, "dgc_lm211_dtna_dmd_site_snta1", U)
double = cell.stock(cytosol, "dgc_lm211_dtna_two_snta1", U)
parts: tuple[Component, ...] = (
    SyntrophinSite(available=scaffold, partner=snta, filled=direct).named("dmd_first"),
    SyntrophinSite(available=assembled, partner=snta, filled=double).named("dmd_second"),
    SyntrophinSite(available=direct, partner=snta, filled=double).named("dtna_second"),
    Access(pool=snta).named("snta1_access"),
    Access(pool=assembled).named("dtna_snta1_access"),
    Access(pool=direct).named("dmd_snta1_access"),
    Access(pool=double).named("dual_snta1_access"),
)
start: dict[Stock, Quantity] = {direct: 0 * U, double: 0 * U}
