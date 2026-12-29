"""MAR07702 RHEA:10994. At low hydroxypyruvate compare AGXT
and HAO1 turnover with or without C2 exchange. HAO1 can supply
glyoxylate, GRHPR can return glycolate. Count both C2 acids on both
sides plus AGXT glycine. NADP stays cytosolic through every reduction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_grhpr import active
from runs.contributions.l06_hao1 import glycolate
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l08_pxmp2 import pore
from runs.contributions.l08_pxmp2_ketone import KetonePore
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_agxt import glyoxylate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlyoxylateRecovery(Component):
    source = (
        "Q9UBQ7 PMID 16198644 recombinant human enzyme glyoxylate Km "
        "1.0 mM. Follow l06_grhpr 1 mM/U, competing NADPH and NADH "
        "scales 0.011 and 2.42 mM, resolving NADPH flux only. Borrow "
        "1/T maximum with buffered protons. Existing site supply retained "
        "since hepatocyte copies and hours lack active fraction and T mapping."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * sites * donor / (0.011 * U * (1 + competitor / (2.42 * U)) + donor)
    reduce = cycle(rate=_capacity * substrate / (1 * U + substrate),
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


class TwoCarbonPore(KetonePore):
    source = (
        "PMID 19352492 mouse small-solute pore. Human C2 selectivity "
        "uncertain. For exchange comparison use l08_pxmp2_ketone "
        "0.25/(U T) on both acids, equal effective volumes. Default off."
    )


acid = cell.stock(cytosol, "glyoxylate", U)
alcohol = cell.stock(cytosol, "glycolate", U)
route = GlyoxylateRecovery(sites=active, substrate=acid, product=alcohol, donor=nadph,
                           spent=nadp, competitor=nadh)
parts: tuple[Component, ...] = (
    route,
    TwoCarbonPore(channel=pore, local=glyoxylate, cyt=acid, permeability=0 / (U * T)).named("glyoxylate_pore"),
    TwoCarbonPore(channel=pore, local=glycolate, cyt=alcohol, permeability=0 / (U * T)).named("glycolate_pore"),
    # This one ceiling now also covers the LDHA oxidation of glyoxylate to
    # oxalate in l06b_glyoxylate_oxalate, R-HSA-389862, which spends this
    # pool alongside the reduction above. One policy per stock, so no
    # second one is added and no import of that module is needed here.
    Access(pool=acid).named("glyoxylate_c_access"),
    Access(pool=glyoxylate).named("glyoxylate_perox_access"),
    Access(pool=glycolate).named("glycolate_perox_access"),
)
start: dict[Stock, Quantity] = {acid: 0 * U, alcohol: 0 * U}
