"""Optional neuronal GAP43 pulse draws on shared FBLL1 and ribosomes.

PMID 39570315, neuronal differentiation studies link FBLL1-dependent
GAP43 mRNA Nm to greater GAP43 protein output. Represent this as higher
effective initiation, a provisional mechanism and magnitude. Assume guide
exchange within the existing active particle pool and nuclear modification
before export. Supply both nuclear message and active particles to model
that context. Zero pulse at baseline leaves neuronal expression unknown.

One message takes one route. Both cytosolic forms have the same lifetime
and load a common engaged population, so only one completion produces
GAP43 and returns the ribosome to other templates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_fbll1 as box, l07_kmt2a as donor, translation as tr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Gap43Processing(Component):
    source = (
        "A6NHQ2 RHEA:58956. Resolve one representative ribose, proton implicit. "
        "Borrow l04_fbll1 label rate. Assume rapid export after modification "
        "and competing unmodified export at the unit-enzyme, unit-SAM hazard."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    export = parameter(1 / T, nonnegative=True)
    label = cycle(rate=k * enzyme * sam * precursor,
                  per_cycle=[move(1, precursor, marked), spend(1, sam), form(1, sah)],
                  publish_extent=True)
    bypass = flow(source=precursor, target=plain, rate=export * precursor)


class PlainInitiation(Component):
    source = "Assume half the standard Translation loading coefficient for plain GAP43."
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loading = parameter(0.5 / (U * T), nonnegative=True)
    start_plain = flow(source=free, target=engaged, rate=loading * message * free)


pulse = cell.stock(nucleus, "gap43_message_pulse", U)
plain = cell.stock(cytosol, "gap43_unmodified_message", U)
marked = cell.stock(cytosol, "gap43_nm_message", U)
inactive = cell.stock(cytosol, "gap43_inactive_message", U)
inactive_plain = cell.stock(cytosol, "gap43_inactive_plain_message", U)
engaged = cell.stock(cytosol, "gap43_ribosomes", U)
protein = cell.stock(cytosol, "gap43_protein", U)
parts: tuple[Component, ...] = (
    Gap43Processing(enzyme=box.active, precursor=pulse, sam=donor.sam, sah=donor.sah,
                    plain=plain, marked=marked),
    RemodelerAccess(pool=pulse).named("gap43_processing_access"),
    PlainInitiation(message=plain, free=tr.free, engaged=engaged),
    tr.Translation(message=marked, free=tr.free, engaged=engaged, product=protein).named("translate_gap43"),
    tr.MessageDecay(message=marked, inactive=inactive).named("gap43_nm_decay"),
    tr.MessageDecay(message=plain, inactive=inactive_plain).named("gap43_plain_decay"),
    degradation(protein, 0.05 / T, source="Assume 20 T lifetime including untracked membrane residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pulse, plain, marked, inactive, inactive_plain, engaged, protein)}
