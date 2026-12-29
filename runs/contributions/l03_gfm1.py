"""Q96RP9 PMID 19716793 distinguishes human EF-G1mt translocation
from EF-G2mt recycling. Use a terminal elongation tracer with a
peptidyl-tRNA-Arg in the A site and an already deacylated tRNA in
the P site. Match the existing GFM2 tracer without assigning a native
gene. Follow a canonical stop recognized by MTRF1L (UniProt Q9UGC7).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gfm2 import post
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LastTranslocation(Component):
    source = (
        "Assume one GTP per translocation with prompt E-site exit, "
        "then factor-catalyzed peptide hydrolysis. Buffer water and "
        "protons. Match unit 1 T waits to subsequent GFM2 recycling."
    )
    elongator: Stock = reads_amount(U)
    terminator: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    previous: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    advance = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    translocate = cycle(
        rate=advance * elongator * before * gtp,
        per_cycle=[move(1, before, after), form(1, previous), move(1, gtp, gdp), form(1, pi)],
        publish_extent=True,
    )
    terminate = cycle(
        rate=hydrolysis * terminator * after,
        per_cycle=[move(1, after, post), form(1, chain)], publish_extent=True,
    )


active, release, before, after, previous, chain = (
    cell.stock(matrix, name, U) for name in (
        "active_gfm1", "active_mtrf1l", "pretranslocation_55s_terminal_arg",
        "stop_55s_peptidyl_arg", "released_mito_e_site_trna", "completed_mito_chain_terminal_arg",
    )
)
route = LastTranslocation(elongator=active, terminator=release, before=before, after=after,
                          previous=previous, post=post, chain=chain, gtp=gtp, gdp=gdp, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    *(p for e in (active, release) for p in (
        synthesis(e, 0.1 * U / T, source="Assume unit active delivery."),
        degradation(e, 0.1 / T, source="Borrow GFM2 10 T lifetime."),
    )),
)
# Move the GFM2 pulse upstream to before. Chains count post particles
# plus cumulative splitting. Only splitting releases the Arg tRNA.
start: dict[Stock, Quantity] = {
    active: 1 * U, release: 1 * U, before: 0 * U, after: 0 * U, previous: 0 * U, chain: 0 * U,
}
