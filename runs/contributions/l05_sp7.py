"""Q8TDD2 SP7 (osterix). Made downstream of DLX5, then paired with
RUNX2 at the UCMA promoter.

Physical interaction only: GO:0017151 helicase binding is by
similarity to mouse osterix and RNA helicase A (PMID 17303075), with
no change in activity of either partner shown. No helicase state or
effect is added for it.

Demonstrated change in activity: Reactome R-HSA-8939852 and
R-HSA-8939870 (RUNX2 regulates osteoblast differentiation), SP7 and
RUNX2 bind the UCMA promoter and raise UCMA expression. Upstream, Lee
et al., Biochem Biophys Res Commun 2003 (osteogenic cell models)
place BMP2 induction of osterix through Dlx5. Both are transferred to
a supplied human osteogenic cohort as a hypothesis. Promoter cohorts
start empty, so nothing happens outside that context.

Chain through existing stocks: nuclear DLX5 of l07_dlx5 occupies an
SP7 site, the message uses shared Pol II and ribosomes, nuclear SP7
pairs with the available nuclear RUNX2 of l09_runx2_skp2, and the
pair occupies a UCMA site and yields UCMA message. Other components
see less free DLX5 for RUNX2 P1, less RUNX2 open to SKP2 tagging
while paired or on the promoter, and the shared transcription and
translation load. With matched BMP2 and promoter cohorts, compare
UCMA message and RUNX2 tagging with and without an SP7 site cohort.
Count one DLX5 per occupied SP7 site, one SP7 and one RUNX2 per pair
and per occupied UCMA site.

Assumed: l07_dlx5 scales throughout, 1/(U T) capture and 2 T
residence, MNT completion weight, rapid export and nuclear entry,
10 T free SP7 lifetime, one effective footprint per promoter, and
protection of both factors while paired. UCMA translation and
secretion are left to the UCMA protein itself. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_dlx5 import dlx
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class OsterixSite(PromoterBinding):
    source = "Lee et al. 2003, Dlx5 upstream of osterix. Borrow DLX5 site capture 1/(U T) and 2 T residence."


class UcmaSite(PromoterBinding):
    source = "R-HSA-8939852. Preformed RUNX2:SP7 pair on one effective footprint, same scales."


class OsteoTemplate(MNTTemplate):
    source = "R-HSA-8939870 for UCMA. Assume the MNT completion weight per occupied site, rapid export."


class OsteoPair(Component):
    source = (
        "R-HSA-8939852 joint occupancy. Pairing before promoter contact "
        "is a bookkeeping order. Assumed 1/(U T) encounter and 2 T "
        "residence, as for ZEB2 with Sp1 in l07_cdh11."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=encounter * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, assembled)])
    leave = cycle(rate=release * assembled,
                  per_cycle=[spend(1, assembled), form(1, first), form(1, second)])


sp7 = cell.stock(nucleus, "free_sp7", U)
pair = cell.stock(nucleus, "runx2_sp7", U)
start: dict[Stock, Quantity] = {sp7: 0 * U, pair: 0 * U}
parts: tuple[Component, ...] = (
    OsteoPair(first=runx2, second=sp7, assembled=pair).named("l05_runx2_sp7_pairing"),
    # Pairing and loss draw on free SP7; separation and promoter capture on the pair.
    Access(pool=sp7).named("l05_free_sp7_access"),
    Access(pool=pair).named("l05_runx2_sp7_access"),
    degradation(sp7, 0.1 / T, source="Assume 10 T free factor lifetime, as for DLX5."),
)
messages: dict[str, Stock] = {}
# Promoter sites by gene, for other occupants such as l02_nap1l2.
sites: dict[str, Stock] = {}
for gene, regulator, binding in (("sp7", dlx, OsterixSite), ("ucma", pair, UcmaSite)):
    site, occupied = (cell.stock(nucleus, gene + suffix, U) for suffix in ("_site", "_induced"))
    message, inactive = (cell.stock(cytosol, gene + suffix, U) for suffix in ("_mrna", "_inactive"))
    messages[gene] = message
    sites[gene] = site
    start.update({s: 0 * U for s in (site, occupied, message, inactive)})
    parts += (
        Access(pool=site).named("l05_" + gene + "_site_access"),
        binding(free=regulator, vacant=site, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l05_" + gene + "_contact"),
        OsteoTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=occupied, message=message).named("l05_" + gene + "_template"),
        tr.MessageDecay(message=message, inactive=inactive).named("l05_" + gene + "_decay"),
    )
busy = cell.stock(cytosol, "sp7_ribosomes", U)
start[busy] = 0 * U
parts += (
    tr.Translation(message=messages["sp7"], free=tr.free, engaged=busy,
                   product=sp7).named("translate_sp7"),
)
