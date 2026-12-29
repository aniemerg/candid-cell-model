"""R-HSA-2545196 PMID 2045422 supports C-terminal interchain
bonds for matrix assembly. UniProt P02751 reports two bonds.
Select a compatible homodimer with one accessible GALNT6 reporter
per dimer. Pulse already folded ER chains. Assume sequential transfer
from two oxidized PDIA1 site equivalents (l02_ero1b), returning
reduced sites. This donor assignment and the ordered intermediate
are illustrative. At 1 U oxidized sites and chains assume 1/T chain
capture and 1/T completion. Count two chains from first bond onward.
Only complete dimers occupy one transport slot. Compare ERO1B demand
and TGM2 input at fixed competing COPII cargo."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l02_ero1b import oxidized, reduced
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l02_galnt6 import bare


class FibronectinOxidation(Component):
    source = __doc__
    chain: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    coupling = parameter(0.5 / (U * U * T), nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=coupling * chain * chain * oxidized,
                  per_cycle=[spend(2, chain), form(1, partial), move(1, oxidized, reduced)],
                  publish_extent=True)
    second = cycle(rate=finish * partial * oxidized,
                   per_cycle=[move(1, partial, dimer), move(1, oxidized, reduced)],
                   publish_extent=True)


chain = cell.stock(cytosol, "er_folded_fn1_chain", U)
partial = cell.stock(cytosol, "er_fn1_single_disulfide_dimer", U)
dimer = cell.stock(cytosol, "er_fn1_dimer", U)
loaded = cell.stock(cytosol, "copii_fn1_dimer", U)
outbound = cell.stock(cytosol, "outbound_fn1_dimer", U)
reaction = FibronectinOxidation(
    chain=chain,
    partial=partial,
    dimer=dimer,
    loaded=loaded,
    outbound=outbound,
    oxidized=oxidized,
    reduced=reduced,
)
parts: tuple[Component, ...] = (reaction, 
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound,
            arrived=bare).named("fn1_dimer_export"),
)
start: dict[Stock, Quantity] = {
    chain: 0 * U,
    partial: 0 * U,
    dimer: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
}
