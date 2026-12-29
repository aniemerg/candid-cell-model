"""An HRSP12-dependent route out of the marked cytosolic template pool.

R03 P52758 RNA binding IDA 301881. The intrinsic endonuclease annotation
301885 is by similarity. Human m6A RNA work (Mol Cell 2019, PII
S1097276519301455) supports RIDA/HRSP12 as adaptor between YTHDF2 and
RNase P/MRP. Assign catalysis to MRP in this example. No direct RIDA
hydrolysis or particular chemistry at fragment ends is inferred.

Assume a small exchanging fraction of nuclear MRP is available to
cytosolic substrates. Its physical route is unknown. Assume eligible
binding contexts within the synthetic m6A cohort, pooled into a rate.
At 0.1 U cytosolic MRP and unit adaptor and reader, allocate 0.125/T
of the original 0.25/T extra marked loss to this pathway. Keep the
other half in l04_wmm. Each hydrolysis removes one intact template,
yielding two RNA fragments with no nucleotide debit. Only water is
implicit. Already committed translations may finish.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l04_rpp40 as particles, l04_wmm as wmm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MrpAccess(Component):
    source = "Assume 1 T mean cytosolic residence and proportional allocation with MRP disassembly."
    nuclear: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    mobilize = parameter(0.1 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(nuclear, capacity=ceiling * nuclear, grant=proportional)
    arrive = flow(source=nuclear, target=cyt, rate=mobilize * nuclear)
    recycle = flow(source=cyt, target=nuclear, rate=recovery * cyt)


class MarkedCleavage(Component):
    source = "P52758. Low-occupancy approximation with reusable HRSP12, YTHDF2 and MRP."
    adaptor: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    activity = parameter(1.25 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    hydrolyze = cycle(
        rate=activity * enzyme * adaptor * reader * substrate,
        per_cycle=[spend(1, substrate), form(2, fragments)], publish_extent=True,
    )


mrp = cell.stock(cytosol, "available_rnase_mrp", U)
adaptor = cell.stock(cytosol, "available_hrsp12", U)
reader = cell.stock(cytosol, "available_ythdf2", U)
fragments = cell.stock(cytosol, "mrp_cut_rna_fragments", U)
access = MrpAccess(nuclear=particles.mrp, cyt=mrp)
cleavage = MarkedCleavage(
    adaptor=adaptor, reader=reader, enzyme=mrp, substrate=wmm.marked, fragments=fragments,
)
parts: tuple[Component, ...] = (access, cleavage)
# Synthetic closed adaptor and reader cohorts, with MRP initially nuclear.
start: dict[Stock, Quantity] = {mrp: 0 * U, adaptor: 1 * U, reader: 1 * U, fragments: 0 * U}
