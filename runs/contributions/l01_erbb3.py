"""Compare IRS1 versus ERBB3 docking at fixed PI3K and variable NRG1.
Each dimer state holds one ligand and one of each receptor, including
one unmarked HER2 Y1248 tail. Track one phosphate per marked HER3.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l12_ptpn18 import free as her2
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeregulinPair(Component):
    source = (
        "P21860 isoform 1. PMID 20351256 reports isolated HER3 kinase "
        "activity. Resolve the predominant heterodimer route with HER2 "
        "as writer, PMID 7538656 for PI3K recruitment. Assume rapid "
        "partner exchange from unmarked active HER2, one effective p85 "
        "site and stable ligand retention after marking. Borrow unit "
        "NRG3 contact and TEK phosphorylation and lipid turnover scales. "
        "Resolve neither the secreted isoform nor receptor internalization."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    receptor_access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    writer_access = share(writer, capacity=ceiling * writer, grant=proportional)
    pair_access = share(pair, capacity=ceiling * pair, grant=proportional)
    # l09_rnf41_active_erbb3 docks RNF41 on the marked dimer beside PI3K docking.
    marked_access = share(marked, capacity=ceiling * marked, grant=proportional)
    bind = cycle(rate=association * ligand * receptor * writer,
                 per_cycle=[spend(1, ligand), spend(1, writer), move(1, receptor, pair)])
    separate = cycle(rate=release * pair,
                     per_cycle=[form(1, ligand), form(1, writer), move(1, pair, receptor)])
    mark = cycle(rate=path.activation * pair * atp,
                 per_cycle=[move(1, pair, marked), move(1, atp, adp)], publish_extent=True)
    signal = cycle(rate=path.conversion * bound * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


ligand, receptor, pair, marked, bound = (
    cell.stock(cytosol, name, U) for name in (
        "outside_nrg1", "surface_erbb3", "nrg1_her3_her2", "nrg1_pher3_her2", "nrg1_pher3_her2_pi3k",
    )
)
parts: tuple[Component, ...] = (
    HeregulinPair(ligand=ligand, receptor=receptor, writer=her2, pair=pair, marked=marked,
                  bound=bound, lipid=pip2, product=pip3, atp=atp_c, adp=adp_c),
    EffectorBinding(site=marked, free=free, bound=bound).named("erbb3_pi3k"),
    synthesis(receptor, 0 * U / T, source="Optional surface ERBB3 pulse."),
    degradation(receptor, 0.05 / T, source="Assume 20 T free receptor lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, receptor, pair, marked, bound)}
