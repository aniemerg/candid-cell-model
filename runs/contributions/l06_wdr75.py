"""Compare a WDR75-limited processome cohort under equal Pol I turnover.

Move 0.25 U from l05_processome.available to incomplete. Compare 0 or
0.25 U free WDR75 at the same nonzero vulnerability (e.g. 0.5/T).
Follow sl1.recruit and 47S release before comparing A1 processing.
Count each set in incomplete, available, captured, pre and post. Pol I
units lost to this route join the existing retired inventory.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_utpa, l05_processome as ss, l07_sl1, l09_polr1a
from runs.nuclear_inventory import cell, nucleus


class WDR75Support(Component):
    source = (
        "Q8IWA0 rows 527532 (IDA), 527534 (IMP). PMC8901908 human "
        "cell depletion experiments link WDR75 to RPA194 stability. "
        "Proxy protection by intact UTP-A-containing sets across early "
        "states. Assume one effective WDR75 per completed set, stable "
        "association and 1/T assembly at 0.25 U factor. Hypothesize "
        "susceptibility of free Pol I only, halved at 0.125 U sets. "
        "No direct contact inferred. Share demand with promoter recruitment "
        "above 3/T. Instability challenge absent in the reference run."
    )
    factor: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(polymerase, capacity=ceiling * polymerase, grant=proportional)
    assembly = parameter(4 / (U * T), nonnegative=True)
    vulnerability = parameter(0 / T, nonnegative=True)
    complete = cycle(
        rate=assembly * factor * incomplete,
        per_cycle=[spend(1, factor), spend(1, incomplete), form(1, ready)],
        publish_extent=True,
    )
    retire = flow(
        source=polymerase, target=retired,
        rate=vulnerability * polymerase * (0.125 * U) / (ready + captured + pre + post + 0.125 * U),
        publish_total=True,
    )


free = cell.stock(nucleus, "unbound_wdr75", U)
incomplete = cell.stock(nucleus, "ssu_sets_lacking_wdr75", U)
support = WDR75Support(
    factor=free, incomplete=incomplete, ready=ss.available, captured=l04_utpa.captured,
    pre=ss.pre, post=ss.post, polymerase=l07_sl1.pol1_free, retired=l09_polr1a.retired,
)
parts: tuple[Component, ...] = (support,)
start: dict[Stock, Quantity] = {free: 0 * U, incomplete: 0 * U}


class Wdr43Recruitment(Component):
    source = (
        "CPX-2450 and PMID 22916032. WDR43 Q15061 and WDR75 Q8IWA0 "
        "share UTP-A, without requiring a binary complex. Assume one "
        "functional allotment each. Resolve WDR43 first as an accounting "
        "order, borrowing WDR75 recruitment. Closed short pulse, with "
        "no conversion of hepatocyte half-lives to T."
    )
    scaffold: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    recruit = cycle(rate=support.assembly * scaffold * subunit,
                    per_cycle=[spend(1, scaffold), spend(1, subunit), form(1, partial)],
                    publish_extent=True)


# Move the WDR43-limited fraction of incomplete to early. Vary WDR43
# at fixed WDR75 and compare intact sets and early 47S capture.
# Each newly formed incomplete set carries WDR43 thereafter.
early = cell.stock(nucleus, "ssu_sets_lacking_wdr43_wdr75", U)
wdr43 = cell.stock(nucleus, "unbound_wdr43", U)
parts += (Wdr43Recruitment(scaffold=early, subunit=wdr43, partial=incomplete),)
start.update({early: 0 * U, wdr43: 0 * U})
