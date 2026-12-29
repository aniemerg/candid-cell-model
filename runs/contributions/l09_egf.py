"""P01133 PMID 12297050 resolves a human 2:2 EGF:EGFR ectodomain.
Use soluble mature EGF as the incoming ligand. Do not assign GEF
chemistry. Select the Tyr1045 branch of l12_spry2 to compare Cbl
capture of SPRY2 at fixed Cbl and varying ligand. Count two EGFR
and two ligands per pair and one each per downstream pY1045 client
including tagged cargo. Ligand fate after commitment unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l07_zgpat import message
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_spry2 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EGFRecruitment(Component):
    source = (
        "Lump ER insertion, maturation and trafficking into a 2 T "
        "delay. As in l06_insr, represent an outside pulse at the "
        "cell boundary. Assume 1 T capture at unit input and 2 T "
        "residence at each binding stage. Resolve two trans transfers "
        "at half the unit single-site scale. Track receptor chains "
        "individually from Cbl accessibility onward."
    )
    immature: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    maturation = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    present = flow(source=immature, target=surface, rate=maturation * immature)
    capture = cycle(rate=binding * surface * ligand,
                    per_cycle=[move(1, surface, bound), spend(1, ligand)])
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, surface), form(1, ligand)])
    assemble = cycle(rate=pairing * bound * bound,
                     per_cycle=[spend(2, bound), form(1, pair)])
    separate = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, bound)])
    expose = cycle(rate=transfer * pair * atp,
                   per_cycle=[spend(1, pair), form(2, marked), move(2, atp, adp)],
                   publish_extent=True)


engaged, immature, surface, ligand, bound, pair = (
    cell.stock(cytosol, name, U) for name in (
        "egfr_ribosomes", "immature_egfr", "unliganded_surface_egfr",
        "mature_egf_outside", "egf_egfr_monomer", "egf_egfr_dimer",
    )
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=immature).named("translate_egfr"),
    Access(pool=bound).named("ligated_egfr_access"),
    Access(pool=pair).named("dimerized_egfr_access"),
    EGFRecruitment(immature=immature, surface=surface, ligand=ligand, bound=bound,
                   pair=pair, marked=receptor, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (engaged, immature, surface, ligand, bound, pair)}
