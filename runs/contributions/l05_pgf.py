"""P49763. Human biological fluids doi:10.1038/3780050 support
soluble FLT1 complexation of PlGF-2 and VEGFA165. Keep this decoy
distinct from the stimulated FLT1 kinase pool. doi:10.1038/sj.onc.1201545
did not detect PlGF-dependent PLC-gamma phosphorylation in the studied
endothelial context. Compare VEGFA165 available for KDR and fibronectin
at fixed soluble binding capacity with or without a PlGF dimer pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_vegfa_fn import vegf
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleFltCapture(MatrixContact):
    source = (
        "One effective soluble receptor pair per ligand dimer. Assume "
        "equal 1/(U T) association and 2 T residence without clearance."
    )


decoy, pgf, held, trapped = states = tuple(cell.stock(cytosol, key, U) for key in (
    "soluble_flt1_pair", "outside_plgf2_dimer", "sflt1_plgf2", "sflt1_vegfa165",
))
parts: tuple[Component, ...] = (
    SolubleFltCapture(receptor=decoy, matrix=pgf, bound=held).named("sflt1_pgf"),
    SolubleFltCapture(receptor=decoy, matrix=vegf, bound=trapped).named("sflt1_vegf"),
    Access(pool=decoy).named("soluble_flt1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
