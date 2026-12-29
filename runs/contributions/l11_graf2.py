"""At matched WDR44, active Rab11A and mature beta-catenin cargo,
vary GRAF2. Compare AP1B reuse, cadherin arrival and RhoA-GTP.
Include tubules in CDH1 and beta-catenin totals only after coat
release. One phosphate appears for each GDP switch produced.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l06_cdh1_ap1b as cargo, l11_wdr44 as wdr
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GrafTubule(Component):
    source = (
        "A1A4S6 PMID 32344433 GRAF2 and WDR44 in nascent E-cadherin "
        "export in cultured cells. Hypothesize an AP1B-fed subset "
        "using tubular endosomes, with permissive MICAL1 and Rab8. "
        "Resolve one route from the pooled transit, borrowing AP1B "
        "0.8/T uncoating and exit hazards at unit partners. Assume "
        "both Rab11-WDR44 forms support exit. PMID 11432776 recombinant "
        "Graf2 acts on RhoA. Borrow ARHGAP18 1/(U T) hydrolysis, "
        "water buffered. No requirement for RhoA hydrolysis in export."
    )
    graf: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    clathrin: Stock = reads_amount(U)
    tubule: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    sorting = parameter(0.8 / (U * T), nonnegative=True)
    transit = parameter(0.8 / (U * T), nonnegative=True)
    turn = cycle(rate=activity * graf * rho,
                 per_cycle=[move(1, rho, inactive), form(1, pi)], publish_extent=True)
    divert = cycle(rate=sorting * graf * loaded,
                   per_cycle=[move(1, loaded, tubule), form(1, adaptor), form(1, clathrin)],
                   publish_extent=True)
    export = flow(source=tubule, target=surface, rate=transit * tubule * (partner + marked),
                  publish_total=True)


active = cell.stock(cytosol, "membrane_graf2", U)
tubule = cell.stock(cytosol, "tubular_endosome_cdh1_ctnnb1", U)
loaded = cargo.loaded["mature_beta"]
parts: tuple[Component, ...] = (
    GrafTubule(graf=active, rho=signal, inactive=membrane, pi=phosphate_c, loaded=loaded,
               adaptor=cargo.coat.adaptor, clathrin=cargo.coat.lattice, tubule=tubule,
               partner=wdr.held, marked=wdr.stable, surface=cargo.pair),
    Access(pool=loaded).named("ap1b_beta_transit_access"),
    synthesis(active, 0 * U / T, source="Optional GRAF2 pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, tubule: 0 * U}
