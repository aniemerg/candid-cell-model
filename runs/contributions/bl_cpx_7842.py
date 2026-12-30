'Human Complex Portal CPX-7842, complex-9606.tsv line 1188. Retromer complex, VPS26A variant. VPS26A O75436 x1, VPS35 Q96QK1 x1, VPS29 Q9UBQ0 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 17891154, 11102511, 30072228.'

# One free VPS26A joins the VPS35 and VPS29 intermediate also available for VPS26B. Assume this
# trimer can retrieve WLS through the SNX3 route while recruiting from the same endosomal pool.
# R-HSA-3247839 and PMIDs 18160348 and 21725319 support WLS-retromer coupling. The
# paralog-specific preference is unmeasured. Read PI3P as a permissive membrane signal.
# Successful carrier departure or failed unloading restores the intact trimer.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_wls_retromer as route
from runs.contributions.bl_cpx_7843 import core as core
from runs.contributions.l09_turnover import Access
from runs.contributions.partner_vps26a import free as vps26a
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-7842, complex-9606.tsv line 1188. Retromer complex, VPS26A variant. VPS26A O75436 x1, VPS35 Q96QK1 x1, VPS29 Q9UBQ0 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 17891154, 11102511, 30072228. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


complete = cell.stock(cytosol, "cpx_7842_complete", U)
held = cell.stock(cytosol, "cpx_7842_wls", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_7842_complete_access"),
    Contact(left=core, right=vps26a, joined=complete).named("cpx_7842_complete_contact"),
    Access(pool=held).named("cpx_7842_held_access"),
    route.RetromerWlsAssociation(cargo=route.wls, trimer=complete, lipid=route.early_pi3p,
                                 held=held, carrier=route.carrier,
                                 binding=0.25 / (U * T),
                                 exit_rate=0.2 / T).named("cpx_7842_wls"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
    held: 0 * U,
}
