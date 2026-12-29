"""Q9UK76 JPT1 (HN1). Counters AKT marking of GSK3B and returns active kinase.

PMID 21323578 (Varisli et al. 2011, DNA Cell Biol; PC-3, LNCaP, DU145
and MCF-7 cells): HN1 knockdown raises Akt Ser473 and GSK3beta Ser9
phosphorylation and beta-catenin accumulates. PMID 25169422 (Varisli
et al. 2015, J Cell Biochem; PC-3 and MDA-MB231 cells): HN1 physically
associates with the GSK3beta and beta-catenin destruction complex,
sits in the cytoplasm especially when GSK3beta carries Ser9 phosphate,
and ectopic HN1 increases beta-catenin degradation. PMID 8524413
(Cross et al. 1995, Nature): insulin inhibits GSK3 through serine
phosphorylation by protein kinase B. PMID 22155408 on androgen
receptor loss is not used.

The cell had Ser9-marked GSK3B only through PKA on the GSKIP anchor
(l05_gskip). Two additions.

AKT route. Active cytosolic AKT1 (l04_brf1_akt) marks eligible GSK3B
(l09_fbxo17) on Ser9 with one ATP, into the l05_gskip marked pool,
whose 0.5/T erase returns it. This is the signaling JPT1 is said to
oppose. It is new and acts without JPT1 whenever AKT1 is active.

JPT1 route. One free JPT1 takes one Ser9-marked GSK3B and releases it
unmarked with one phosphate. Recruitment of the marked kinase is the
supported association. Faster loss of the mark from the JPT1-held
kinase is an assumption that gives the observed direction (less Ser9
mark and more beta-catenin loss with more HN1). The phosphatase is not
named and is pooled into the release rate. The rise in Akt Ser473 on
knockdown points to an upstream action as well, which is not modeled.

Second step: eligible GSK3B is the kinase read by the beta-catenin
degron route, LRP6 priming, tau and the other clients of that pool.
AKT1 lowers it and JPT1 restores it. Off without JPT1, which starts at
zero. Compare degron marking and Ser9-marked GSK3B across JPT1 at
matched AKT1. GSK3B counts once across eligible, marked, GSKIP-bound,
JPT1-held and disposal states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l05_gskip import marked
from runs.contributions.l09_fbxo17 import client as gsk3b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AktSerNine(Component):
    source = (
        "PMID 8524413, protein kinase B inactivates GSK3 by serine "
        "phosphorylation. Ser9 as the site is the standard assignment "
        "and is not in that abstract. No rate transcribed. Assumed "
        "1/(U U T) at unit kinase, substrate and ATP, the scale "
        "l05_gskip uses for PKA on the same site. Kinase read and "
        "retained. Removal stays with the l05_gskip erase."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)


class JptReturn(Component):
    source = (
        "PMID 25169422 for association with GSK3beta, preferentially "
        "with the Ser9-marked form in the cytoplasm. No rate measured. "
        "Assumed 1:1 capture at 1/(U T) with 2 T unproductive "
        "residence, and release of unmarked kinase at 1/T, twice the "
        "0.5/T bare erase of l05_gskip. JPT1 is returned on either exit."
    )
    adaptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    exposure = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * adaptor * marked,
                    per_cycle=[spend(1, adaptor), spend(1, marked), form(1, pair)])
    leave = cycle(rate=escape * pair,
                  per_cycle=[spend(1, pair), form(1, adaptor), form(1, marked)])
    restore = cycle(rate=exposure * pair,
                    per_cycle=[spend(1, pair), form(1, adaptor), form(1, kinase), form(1, pi)],
                    publish_extent=True)


jpt, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_jpt1", "jpt1_gsk3b_pser9",
))
parts: tuple[Component, ...] = (
    AktSerNine(kinase=akt, substrate=gsk3b, marked=marked, atp=atp_c,
               adp=adp_c).named("l06_akt1_gsk3b_ser9"),
    JptReturn(adaptor=jpt, marked=marked, pair=pair, kinase=gsk3b,
              pi=phosphate_c).named("l06_jpt1_gsk3b_return"),
    Access(pool=jpt).named("l06_available_jpt1_access"),
    synthesis(jpt, 0 * U / T, source="Optional JPT1 supply. No Translation makes it."),
    degradation(jpt, 0.05 / T, source="Assumed 20 T free lifetime. Kinase-bound form protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
