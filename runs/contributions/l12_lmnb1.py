"""P20700, PMID 14504265. Mammalian interphase nuclei contain
both cleaved unmethylated and methylated lamin B1. Follow the
processed cohort entering lamina domains. Use LMNB1 in place of
the generic l01_icmt terminal pulse to avoid overlapping saturated
substrates. Compare INPP5E delivery and PEMT output at fixed FPP
and SAM with variable LMNB1 input. Each modified chain retains one
C15 group. One tripeptide exits per cleavage and one methyl group
stays with each ester, including incorporated dimers (two each).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_icmt as icmt, l12_fntb as ft
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LaminPrenylation(ft.CargoPrenylation):
    source = "Borrow dilute FNTA:FNTB transfer at 1/(U² T). Resolve subsequent processing separately."


class LaminCleavage(Component):
    source = (
        "Assume rapid access to nuclear envelope RCE1, buffered "
        "water and 1/T cleavage at unit protease to match the "
        "upstream unit-input transfer. Pool ER and inner membrane "
        "enzyme access as in the shared ICMT terminal reaction."
    )
    enzyme: Stock = reads_amount(U)
    lipidated: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=rate * enzyme * lipidated,
                per_cycle=[move(1, lipidated, cleaved), form(1, fragment)], publish_extent=True)


class LaminAssembly(Component):
    source = (
        "Resolve a methylation-dependent lamina subpopulation only. "
        "Assume stable dimers over the pulse and a lumped 1/(U T) "
        "encounter with identical-chain symmetry."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * chain * chain / 2,
                 per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


rce1 = cell.stock(cytosol, "active_rce1", U)
precursor, lipidated, cleaved, ester, fragment, dimer = states = tuple(
    cell.stock(nucleus, "lmnb1_" + name, U) for name in
    ("precursor", "farnesylated", "cleaved", "methyl_ester", "tripeptide", "lamina_dimers")
)
parts: tuple[Component, ...] = (
    LaminPrenylation(enzyme=ft.active, precursor=precursor, lipid=ft.fpp, mature=lipidated, ppi=ft.ppi),
    LaminCleavage(enzyme=rce1, lipidated=lipidated, cleaved=cleaved, fragment=fragment),
    icmt.TerminalEsterification(enzyme=icmt.active, acceptor=cleaved, ester=ester,
                                donor=icmt.sam, spent=icmt.sah).named("lmnb1_esterification"),
    LaminAssembly(chain=ester, dimer=dimer),
    synthesis(rce1, 0.02 * U / T, source="Assume unit protease supply balance as for ICMT."),
    degradation(rce1, 0.02 / T, source="Borrow ICMT mean lifetime of 50 T."),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in states}, rce1: 1 * U}
