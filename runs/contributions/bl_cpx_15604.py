'Human Complex Portal CPX-15604, complex-9606.tsv line 1962. VCP-remodelling complex. VCP P55072 x1, ASPSCR1 Q9BZE9 x1, VCPKMT Q9H867 x1, S-adenosylmethionine CHEBI:59789 x1 in the donor-loaded state on VCPKMT. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 37456834, 26544960, 22948820, 36656859.'

# ASPSCR1 can hold one VCP monomer for VCPKMT. PMIDs 37456834 and 36656859 support this
# remodelling context. Assume accessibility of one processed ASPSCR1 cohort, without inferring
# that its N-terminal modification is required. Track only the monomer window, leaving
# disassembly of unknown-mark mature hexamers unresolved.
# Use each K315 methyl state of l04_vcpkmt, allowing early release of writer and substrate. One
# donor binds the trimer per methyl transfer. Every successful transfer consumes one SAM and
# returns one SAH. A fraction of writers remain bound. Otherwise return free VCPKMT and an
# ASPSCR1-bound monomer. At three marks allow exchange but no additional methyl transfer. Rapid
# nucleocytosolic SAM and SAH exchange follows l04_vcpkmt. All released chains rejoin the same
# assembly window. Do not create a second free VCP, writer or cofactor supply.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_vcpkmt as methyl
from runs.contributions.bl_nta_aspscr1 import client as aspscr1_client
from runs.contributions.l04_vcpkmt import active as writer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-15604, complex-9606.tsv line 1962. VCP-remodelling complex. VCP P55072 x1, ASPSCR1 Q9BZE9 x1, VCPKMT Q9H867 x1, S-adenosylmethionine CHEBI:59789 x1 in the donor-loaded state on VCPKMT. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 37456834, 26544960, 22948820, 36656859. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class MethylTransfer(Component):
    source = "CPX-15604. One SAM per methyl group. Illustrative writer retention and rate."
    loaded: Stock = reads_amount(U)
    following: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.4 / T, nonnegative=True)
    retention = parameter(0.65, within=(0, 1))
    retain = cycle(
        rate=retention * turnover * loaded,
        per_cycle=[spend(1, loaded), form(1, following), form(1, spent)], publish_extent=True,
    )
    release = cycle(
        rate=(1 - retention) * turnover * loaded,
        per_cycle=[spend(1, loaded), form(1, occupied), form(1, enzyme), form(1, spent)],
        publish_extent=True,
    )


bare = methyl.free[0]
aspscr1 = aspscr1_client.processed
pair = cell.stock(cytosol, "cpx_15604_pair", U)
complete = cell.stock(cytosol, "cpx_15604_complete", U)
pair1 = cell.stock(cytosol, "cpx_15604_aspscr1_me1", U)
complete1 = cell.stock(cytosol, "cpx_15604_trimer_me1", U)
pair2 = cell.stock(cytosol, "cpx_15604_aspscr1_me2", U)
complete2 = cell.stock(cytosol, "cpx_15604_trimer_me2", U)
pair3 = cell.stock(cytosol, "cpx_15604_aspscr1_me3", U)
complete3 = cell.stock(cytosol, "cpx_15604_trimer_me3", U)
loaded0 = cell.stock(cytosol, "cpx_15604_sam_me0", U)
loaded1 = cell.stock(cytosol, "cpx_15604_sam_me1", U)
loaded2 = cell.stock(cytosol, "cpx_15604_sam_me2", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("cpx_15604_pair_access"),
    Contact(left=bare, right=aspscr1, joined=pair).named("cpx_15604_pair_contact"),
    Access(pool=complete).named("cpx_15604_complete_access"),
    Contact(left=pair, right=writer, joined=complete,
            on_rate=0.6 / (U * T)).named("cpx_15604_complete_contact"),
    Access(pool=pair1).named("cpx_15604_pair1_access"),
    Access(pool=complete1).named("cpx_15604_complete1_access"),
    Contact(left=methyl.free[1], right=aspscr1, joined=pair1).named("cpx_15604_me1_pair"),
    Contact(left=pair1, right=writer, joined=complete1,
            on_rate=0.6 / (U * T)).named("cpx_15604_me1_trimer"),
    Access(pool=pair2).named("cpx_15604_pair2_access"),
    Access(pool=complete2).named("cpx_15604_complete2_access"),
    Contact(left=methyl.free[2], right=aspscr1, joined=pair2).named("cpx_15604_me2_pair"),
    Contact(left=pair2, right=writer, joined=complete2,
            on_rate=0.6 / (U * T)).named("cpx_15604_me2_trimer"),
    Access(pool=pair3).named("cpx_15604_pair3_access"),
    Contact(left=methyl.free[3], right=aspscr1, joined=pair3).named("cpx_15604_me3_pair"),
    Contact(left=pair3, right=writer, joined=complete3,
            on_rate=0.6 / (U * T)).named("cpx_15604_me3_trimer"),
    Access(pool=loaded0).named("cpx_15604_loaded0_access"),
    Contact(left=complete, right=methyl.sam, joined=loaded0,
            on_rate=0.7 / (U * T)).named("cpx_15604_me0_donor"),
    MethylTransfer(loaded=loaded0, following=complete1, occupied=pair1,
                   enzyme=writer, spent=methyl.sah).named("cpx_15604_me0_transfer"),
    Access(pool=loaded1).named("cpx_15604_loaded1_access"),
    Contact(left=complete1, right=methyl.sam, joined=loaded1,
            on_rate=0.7 / (U * T)).named("cpx_15604_me1_donor"),
    MethylTransfer(loaded=loaded1, following=complete2, occupied=pair2,
                   enzyme=writer, spent=methyl.sah).named("cpx_15604_me1_transfer"),
    Access(pool=loaded2).named("cpx_15604_loaded2_access"),
    Contact(left=complete2, right=methyl.sam, joined=loaded2,
            on_rate=0.7 / (U * T)).named("cpx_15604_me2_donor"),
    MethylTransfer(loaded=loaded2, following=complete3, occupied=pair3,
                   enzyme=writer, spent=methyl.sah).named("cpx_15604_me2_transfer"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    complete: 0 * U,
    pair1: 0 * U,
    complete1: 0 * U,
    pair2: 0 * U,
    complete2: 0 * U,
    pair3: 0 * U,
    complete3: 0 * U,
    loaded0: 0 * U,
    loaded1: 0 * U,
    loaded2: 0 * U,
}
