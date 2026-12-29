"""Complete ER docking sites for the shared ASNA1 dimer.

O00258 PMID 23041287. doi:10.1038/s41598-019-48363-2 supports
WRB-dependent CAML integration and reports CAML excess. McDowell
et al., Mol Cell 2020 S109727652030575X, support heterotetramer
formation on carrier engagement. Count two WRB:CAML pairs per available
site, with final rearrangement implicit on docking. Only supplement
the existing intact receptor input with an optional unassembled cohort.

Compare VAMP2 docking and SEC61B insertion across WRB inputs at fixed
CAML. Count each chain once per pair and twice per free or VAMP2-docked
site. Include the existing intact site supply and loss twice per chain
type. Assume assembled sites persist until their existing turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_bag6 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GetSiteAssembly(Component):
    source = (
        "As in BAG6 use cytosol to index ER-facing sites. Borrow "
        "1 T docking timescale at 1 U partners for each chain or pair."
    )
    wrb: Stock = reads_amount(U)
    caml: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    stabilize = cycle(rate=binding * wrb * caml, per_cycle=[move(1, wrb, pair), spend(1, caml)])
    assemble = cycle(rate=pairing * pair * pair,
                     per_cycle=[spend(2, pair), form(1, site)], publish_extent=True)


wrb, caml, pair = (cell.stock(cytosol, name, U) for name in (
    "er_free_wrb", "er_nascent_caml", "er_wrb_caml_heterodimer",
))
parts: tuple[Component, ...] = (
    GetSiteAssembly(wrb=wrb, caml=caml, pair=pair, site=receptor),
    *(rule for stock, label in ((wrb, "wrb"), (caml, "caml")) for rule in (
        Access(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional delivery to the ER."),
        degradation(stock, 0.1 / T, source="Borrow 10 T receptor lifetime for orphan chains."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (wrb, caml, pair)}
