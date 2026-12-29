"""MTMR12 holds MTM1 in a heterodimer that works on early endosomal PI3P.

At matched MTM1 supply and early PI3P input add an MTMR12 cohort.
Compare free MTM1 left for late endosomal recruitment and soluble
Ins(1,3)P2 clearance with the early PI3P kept for SARA, KIF16B and
PIKfyve. Total MTM1 is free plus heterodimer, as is total MTMR12.
Each hydrolysis keeps one PI backbone and releases one phosphate.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_mtm1 import active as mtm1, reaction as lipid
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp4a import product
from runs.contributions.l11_inpp5f import cleared
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdapterPairing(Component):
    source = (
        "R-HSA-6809680, Q9C0I1 with Q13496. PMID 12847286 (measured, "
        "human platelets and K562): endogenous 3-PAP and myotubularin "
        "coprecipitate, 3-PAP is catalytically inactive and moves "
        "expressed myotubularin off the plasma membrane. PMID 1655747 "
        "(measured, rat brain): 65 kDa and 78 kDa subunits purify in "
        "equal amounts as a 147 kDa native heterodimer, hence 1:1. "
        "PMID 23818870 (measured, zebrafish, mouse, C2C12, human "
        "myotubes): losing either partner lowers the other protein. "
        "No affinity or rate was measured. Assume 1/(U T) association "
        "at unit pools, 20 T mean residence and loss of either subunit "
        "only while free, so pairing protects both. The MTM1 loss stays "
        "with l10_mtm1. Assume 2/T access to free MTMR12. Niu 2022 "
        "hepatocyte MTM1 total 6.88e4 copies/cell (EV2 Tab3 row 5472) "
        "has no MTMR12 counterpart in the table. The paired fraction is "
        "unknown, not zero."
    )
    catalytic: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.05 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(adapter, capacity=ceiling * adapter, grant=proportional)
    bind = cycle(rate=association * catalytic * adapter,
                 per_cycle=[spend(1, catalytic), spend(1, adapter), form(1, paired)],
                 publish_extent=True)
    release = cycle(rate=dissociation * paired,
                    per_cycle=[spend(1, paired), form(1, catalytic), form(1, adapter)])


class HeterodimerPhosphatase(Component):
    source = (
        "R-HSA-6809720 RHEA:12316 at the early endosome membrane. "
        "PMID 1655747 (measured, rat brain, in vitro): the heterodimer "
        "hydrolyzes PtdIns(3)P at three times the rate of the form "
        "lacking the 78 kDa subunit, and Ins(1,3)P2 with one-nineteenth "
        "of its catalytic efficiency. Borrow the threefold gain on the "
        "shared l10_mtm1 turnover and keep its 39/17 U PI3P midpoint, "
        "since the abstract does not assign the gain to kcat or Km. "
        "Assume dilute access to l11_inpp4a early PI3P without the "
        "PI(3,5)P2 coincidence used for free MTM1 on late endosomes. "
        "Leave out heterodimer use of PI(3,5)P2 and its residual "
        "soluble Ins(1,3)P2 activity, 1/19 of the l10_ip34 route. Return "
        "PI to the l11_inpp5f early pool. The catalyst is retained. "
        "Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    gain = parameter(3, nonnegative=True)
    remove = cycle(rate=gain * lipid.turnover * enzyme * (17 / 39) * mono / (1 * U + (17 / 39) * mono),
                   per_cycle=[move(1, mono, plain), form(1, pi)], publish_extent=True)


adapter = cell.stock(cytosol, "free_mtmr12", U)
paired = cell.stock(cytosol, "mtm1_mtmr12_heterodimer", U)
parts: tuple[Component, ...] = (
    AdapterPairing(catalytic=mtm1, adapter=adapter, paired=paired).named("l11_mtmr12_mtm1_pairing"),
    HeterodimerPhosphatase(enzyme=paired, mono=product, plain=cleared,
                           pi=phosphate_c).named("l11_mtmr12_mtm1_early_pi3p"),
    synthesis(adapter, 0 * U / T, source="Optional MTMR12 cohort. Abundance here is unmeasured."),
    degradation(adapter, 0.05 / T, source="Borrow the l10_mtm1 mean 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {adapter: 0 * U, paired: 0 * U}
