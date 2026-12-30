'Human Complex Portal CPX-2840, complex-9606.tsv line 2418. CIAO1-CIAO2A-CIAO3 cytosolic iron-sulfur protein assembly complex. CIAO1 O76071 x1, CIAO2A Q9H5X1 x1, CIAO3 Q9H6Q4 x1, [4Fe-4S] CHEBI:49883 x2 bound on CIAO3. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32222833.'

# PMID 32222833. A CIAO1 and CIAO2A pair joins CIAO3 carrying two [4Fe-4S] units. Assume
# exchange of the previously unpaired CIAO2A cohort. Bound chains are unavailable to IREB2 and
# the direct ACO1 maturation route in l05_glrx3_aco1.
# PMIDs 23615448 and 23891004 motivate a conditional IRP1 insertion route. Assume both clusters
# bind before recruitment and only one is transferred per ACO1. Restore an intact targeting
# pair and singly loaded CIAO3 after transfer. One apo ACO1 becomes one holo ACO1 with four Fe
# and four sulfur atoms. Both cluster positions can exchange through disassembly. No second
# reductive charge.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Niu et al. 2022, doi:10.15252/msb.202210947, EV2 Tab3 row 2710, CC BY 4.0. Primary human
# hepatocyte median 71934 copies of CIAO1. Assume a free fraction of 0.1 and 10000 copies/U
# only locally. Assume input balances free loss before assembly. CIAO3 abundance is
# illustrative.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_cdkal1 import donor as cluster
from runs.contributions.l05_glrx3_aco1 import apo, holo
from runs.contributions.l06_ireb2 import protector as ciao2a
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2840, complex-9606.tsv line 2418. CIAO1-CIAO2A-CIAO3 cytosolic iron-sulfur protein assembly complex. CIAO1 O76071 x1, CIAO2A Q9H5X1 x1, CIAO3 Q9H6Q4 x1, [4Fe-4S] CHEBI:49883 x2 bound on CIAO3. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32222833. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Insertion(Component):
    source = 'PMIDs 23615448 and 23891004 motivate a conditional IRP1 insertion route. Assume both clusters bind before recruitment and only one is transferred per ACO1. Restore an intact targeting pair and singly loaded CIAO3 after transfer. One apo ACO1 becomes one holo ACO1 with four Fe and four sulfur atoms. Both cluster positions can exchange through disassembly. No second reductive charge.'
    complete: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    rate_constant = parameter(0.1 / (U * T), nonnegative=True)
    deliver = cycle(rate=rate_constant * complete * apo,
                    per_cycle=[spend(1, complete), spend(1, apo), form(1, holo),
                               form(1, pair), form(1, remaining)], publish_extent=True)


ciao1 = cell.stock(cytosol, "free_ciao1", U)
ciao3 = cell.stock(cytosol, "free_ciao3", U)
targeting = cell.stock(cytosol, "cpx_2840_targeting", U)
mono = cell.stock(cytosol, "cpx_2840_mono", U)
double = cell.stock(cytosol, "cpx_2840_double", U)
complete = cell.stock(cytosol, "cpx_2840_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=ciao1).named("cpx_2840_ciao1_access"),
    synthesis(ciao1, 0.035967 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ciao1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ciao3).named("cpx_2840_ciao3_access"),
    synthesis(ciao3, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ciao3, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=targeting).named("cpx_2840_targeting_access"),
    Contact(left=ciao1, right=ciao2a, joined=targeting).named("cpx_2840_targeting_contact"),
    Access(pool=mono).named("cpx_2840_mono_access"),
    Contact(left=ciao3, right=cluster, joined=mono).named("cpx_2840_mono_contact"),
    Access(pool=double).named("cpx_2840_double_access"),
    Contact(left=mono, right=cluster, joined=double).named("cpx_2840_double_contact"),
    Access(pool=complete).named("cpx_2840_complete_access"),
    Contact(left=targeting, right=double, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_2840_complete_contact"),
    Insertion(complete=complete, apo=apo, holo=holo, pair=targeting, remaining=mono).named("cpx_2840_aco1"),
)
start: dict[Stock, Quantity] = {
    ciao1: 0.71934 * U,
    ciao3: 0.6 * U,
    targeting: 0 * U,
    mono: 0 * U,
    double: 0 * U,
    complete: 0 * U,
}
