"""ER PIGW competes with CPT1 for palmitoyl-CoA.

Q7Z7B1 GO:0032216 and UniProt Function (by similarity) support acyl
transfer and allow downstream mannosylation without acylation. CHO
experiments (PMID 15635094) motivate active PIGM-PIGX and Dol-P-Man
as donor. Preserve both products rather than assuming loss of unacylated
GPI. Assume equal acceptor efficiencies as a neutral reference. Supply
GlcN-PI explicitly. Pool donor presentation and Dol-P recycling across
ER leaflets. Assume 1 T encounter times at unit stocks, 2/T exit limits."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import share, proportional
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_dolichol import dol_p


class GPIFirstMannose(Component):
    source = __doc__
    pigw: Stock = reads_amount(U)
    complex_m: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    dpm: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    man_acyl: Stock = reads_amount(U)
    man_plain: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    dol_p: Stock = reads_amount(U)
    acylation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    # l03_bbox1 allocates the palmitoyl-CoA shared with the carnitine shuttle.
    acceptor_access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    mannose_access = share(dpm, capacity=ceiling * dpm, grant=proportional)
    acylate = cycle(
        rate=acylation * pigw * precursor * lipid,
        per_cycle=[spend(1, precursor), spend(1, lipid), form(1, acylated), form(1, coa)],
        publish_extent=True,
    )
    canonical = cycle(
        rate=transfer * complex_m * acylated * dpm,
        per_cycle=[spend(1, acylated), spend(1, dpm), form(1, man_acyl), form(1, dol_p)],
        publish_extent=True,
    )
    bypass = cycle(
        rate=transfer * complex_m * precursor * dpm,
        per_cycle=[spend(1, precursor), spend(1, dpm), form(1, man_plain), form(1, dol_p)],
        publish_extent=True,
    )


pigw = cell.stock(cytosol, "er_pigw", U)
complex_m = cell.stock(cytosol, "er_pigm_pigx", U)
precursor = cell.stock(cytosol, "glcn_pi", U)
dpm = cell.stock(cytosol, "dolichyl_phosphate_mannose", U)
acylated = cell.stock(cytosol, "glcn_acyl_pi", U)
man_acyl = cell.stock(cytosol, "man_glcn_acyl_pi", U)
man_plain = cell.stock(cytosol, "man_glcn_pi", U)
reaction = GPIFirstMannose(
    pigw=pigw,
    complex_m=complex_m,
    precursor=precursor,
    dpm=dpm,
    acylated=acylated,
    man_acyl=man_acyl,
    man_plain=man_plain,
    lipid=acyl_c,
    coa=coa,
    dol_p=dol_p,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (pigw, complex_m,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    pigw: 1 * U,
    complex_m: 1 * U,
    precursor: 0 * U,
    dpm: 1 * U,
    acylated: 0 * U,
    man_acyl: 0 * U,
    man_plain: 0 * U,
}
