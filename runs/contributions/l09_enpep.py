"""Q07075. PMID 23888046 human ENPEP structures support
calcium-facilitated angiotensin II processing by zinc-loaded enzyme.
Q9UIQ6 lists angiotensin III as an LNPEP substrate. Assume only its
first aminopeptidase cut, with dilute substrates below competition
and rapid removal of product from LNPEP. No receptor signaling.
Compare EAAT3 and CAT1 uptake after an extracellular peptide pulse.
Total peptide cores are conserved. III plus IV counts liberated Asp
and IV counts liberated Arg before uptake. Hepatocyte half-lives
38.016/38.533 h (PMID 29449567 row 6933) cannot set surface loss in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_cat1 import bath
from runs.contributions.l08_eaat3_asp import outside
from runs.contributions.l09_lnpep import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceTrimming(Component):
    source = (
        "Assume permissive extracellular calcium, buffered water and "
        "one active site equivalent per competent subunit. Borrow "
        "LNPEP low-load 1/(U T) encounter for both reactions."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=activity * enzyme * substrate,
                 per_cycle=[move(1, substrate, shorter), form(1, residue)], publish_extent=True)


active, ii, iii, iv = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_enpep_sites", "external_ang_ii", "external_ang_iii", "external_ang_iv",
))
parts: tuple[Component, ...] = (
    SurfaceTrimming(enzyme=active, substrate=ii, shorter=iii, residue=outside).named("enpep_asp"),
    SurfaceTrimming(enzyme=surface, substrate=iii, shorter=iv, residue=bath).named("lnpep_arg"),
    synthesis(active, 0 * U / T, source="Optional surface ENPEP delivery."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime like vesicular LNPEP."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
