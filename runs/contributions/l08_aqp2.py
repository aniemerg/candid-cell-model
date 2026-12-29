"""P41181 RHEA:29667. Optional collecting duct AQP2 reserve.
PMID 11076974 oocyte localization study motivates three Ser256
phosphorylations per delivered homotetramer. Treat that threshold
as an effective commitment step, not a universal requirement.

Compare cell water and LRRC8A:D response at fixed osmole imbalance
with differing AVPR2 input through shared Gs, cAMP and PKA. Count
four pores per internal tetramer and surface pores individually.
Both sides together conserve water. ATP phosphorylation and reset
move three phosphates per tetramer. Ignore renewal over the pulse.

R-HSA-432232 names the phosphorylated molecule as its own form:
AQP2 tetramer in the transport vesicle membrane plus three ATP give
p-S256-AQP2 tetramer plus three ADP, with PKA as catalyst, and the
summary says the phosphorylated form then traffics to the apical
membrane. This file first lumped that mark with insertion, so the
form did not exist and a marked tetramer could not be reset before
it inserted. PMID 12194985 (measured, MDCK: the role of the putative
phosphorylation sites in targeting and shuttling) and PMID 9227644
(measured, transfected LLC-PK1: PKA phosphorylation in regulated
AQP2 exocytosis) support the mark being required for apical
expression, and l11_myo5b_aqp2 already places the MYO5B carrier
before it. The mark is therefore split out here as its own vesicle
pool with three fates: insertion, which is what distinguishes the
changed form, phosphatase reset back to the unmarked reserve, and
nothing else. Retrieval of inserted pores keeps returning them
directly to the unmarked reserve, which stays an unresolved bypass.

The split keeps the earlier pooled rate on the marking step, so at
low load, where insertion of a marked tetramer is fast against
marking, the previous comparison is reproduced; the intermediate is
now visible and can be held up. Insertion at 1/T is the unit-input
borrow used across these files, and the 0.1/T reset of an uninserted
marked tetramer is assumed, one tenth of insertion, so a marked
tetramer usually inserts. No measured rate for either step, or for
phosphatase action on vesicular p-S256 AQP2, is used: those are
unknowns, not zeros. The apical pores carry their three phosphates
implicitly rather than as a second marked form.

The unmarked reserve is now what PKA and the CDK18 S261 route of
l11_cdk18_aqp2 compete for, which is what that file assumes, and the
marked pool is outside that competition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l12_aqp8 as water
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Aqp2Traffic(Component):
    source = (
        "Assume sequential PKA marks with 1/T per transfer at unit "
        "PKA and ATP. Pool the three into one marking step, which "
        "keeps the former threefold slower rate on that step and now "
        "yields the p-S256 form of R-HSA-432232 rather than inserted "
        "pores. PKA is read and retained. Assume 2 T surface "
        "residence, rapid buffered phosphatase reset on retrieval, a "
        "slower 0.1/T reset of an uninserted marked tetramer, 1/T "
        "insertion of the marked form, and permissive Mg and protons."
    )
    reserve: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    delivery = parameter((1 / 3) / (U * U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    phosphorylate = cycle(rate=delivery * kinase * reserve * donor,
                          per_cycle=[move(1, reserve, marked), move(3, donor, spent)],
                          publish_extent=True)
    insert = cycle(rate=insertion * marked,
                   per_cycle=[spend(1, marked), form(4, pores)],
                   publish_extent=True)
    dephosphorylate = cycle(rate=reset * marked,
                            per_cycle=[move(1, marked, reserve), form(3, pi)],
                            publish_extent=True)
    return_to_reserve = cycle(rate=retrieval * pores / 4,
                              per_cycle=[spend(4, pores), form(1, reserve), form(3, pi)],
                              publish_extent=True)


reserve = cell.stock(cytosol, "internal_aqp2_tetramers", U)
# The p-S256 form of R-HSA-432232, held in the transport vesicle
# membrane and labelled under the cytosol handle as the other AQP2
# pools are. It starts empty, which is an unstimulated cell.
marked = cell.stock(cytosol, "vesicle_aqp2_ps256_tetramers", U)
pores = cell.stock(cytosol, "apical_aqp2_pores", U)
traffic = Aqp2Traffic(reserve=reserve, marked=marked, pores=pores, kinase=pka,
                      donor=atp_c, spent=adp_c, pi=phosphate_c)
# Borrow AQP8 mobility per pore. Water allocation already in l08_aqp1.
exchange = water.WaterExchange(
    channels=pores, na_i=water.sodium_in, na_o=water.sodium_out,
    k_i=water.potassium_in, k_o=water.potassium_out, cl_i=water.chloride_in,
    cl_o=water.chloride_out, inside=water.inside, outside=water.outside,
).named("apical_aqp2_water")
# Insertion and phosphatase reset both draw the marked pool, so it
# carries one allocation policy here, where it is declared.
parts: tuple[Component, ...] = (
    traffic, exchange, Access(pool=marked).named("vesicle_aqp2_ps256_access"),
)
start: dict[Stock, Quantity] = {reserve: 0 * U, marked: 0 * U, pores: 0 * U}
