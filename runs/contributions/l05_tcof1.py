"""Resolve one optional cotranscriptional ribose modification.

Q13428, PMID 26399832 neural crest context. Incoming monoubiquitinated
Treacle and NOLC1 connect polymerase to processing machinery. PMC489999
discusses Treacle association with NOP56. Assume a permissive box C/D
guide and one exposed target per selected nascent 47S. Assume the
existing nucleolar FBL fraction can also participate here. No inferred
site preference or change in the activity of finished ribosomes.

Compare matched NOLC1 pulses with and without competent Treacle. Count
one SAM to SAH per modified chain and follow released 47S into the
processome. Polymerase in the marked state remains engaged until release.
Pool both RNA forms on completion. The existing completion route remains
available for unmarked chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l05_fbl import active, sam, sah
from runs.contributions.l07_sl1 import productive, pol1_free, pre_rrna
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TreaclePlatform(Component):
    source = (
        "Assume 1:1 adaptor pairing with 1 T residence and unit-input "
        "association hazard 1/T. Borrow FBL unit-input methylation "
        "scale at 4 U SAM and basal Pol I completion rate."
    )
    treacle: Stock = reads_amount(U)
    nolc1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    fbl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * U * U * T), nonnegative=True)
    finish = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * treacle * nolc1, per_cycle=[move(1, treacle, pair), spend(1, nolc1)])
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, treacle), form(1, nolc1)])
    mark = cycle(rate=transfer * fbl * pair * pol * donor,
                 per_cycle=[move(1, pol, marked), move(1, donor, product)], publish_extent=True)
    complete = cycle(rate=finish * marked,
                     per_cycle=[move(1, marked, free), form(1, transcript)], publish_extent=True)


treacle, nolc1, pair, marked = (cell.stock(nucleus, name, U) for name in (
    "monoub_tcof1", "monoub_nolc1", "tcof1_nolc1_platform", "pol_i_ribose_marked_chain",
))
parts: tuple[Component, ...] = (
    TreaclePlatform(treacle=treacle, nolc1=nolc1, pair=pair, pol=productive, marked=marked,
                    free=pol1_free, transcript=pre_rrna, fbl=active, donor=sam, product=sah),
    *(rule for stock, label in ((treacle, "tcof1"), (nolc1, "nolc1")) for rule in (
        SubunitAccess(free=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional arrival including upstream monoubiquitination."),
        degradation(stock, 0.1 / T, source="Assume free adaptor lifetime 10 T as for FBL."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (treacle, nolc1, pair, marked)}
