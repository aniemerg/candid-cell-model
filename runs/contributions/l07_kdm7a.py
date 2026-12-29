"""KDM7A reads the same linked H3 tail as PHF8 with a different outcome.

Q6ZMT4 RHEA:60188 and PMID 20023638. The linked K4me3:K9me2 peptide
binds KIAA1718 without detectable K9 demethylation in that assay.
Approximate this limit with reversible nonproductive binding. Standalone
K9me2 can pass through K9me1 to unmodified K9. Exclude K27 processing
from this pulse. Do not interpret the peptide result as a universal block.

At matched KDM7A and PHF8 supply compare the two initial site allocations
in l07_phf8. Each held site reserves one KDM7A and one linked tail in
both K4 and K9 totals. Follow the PHF8 linked extent and shared K9me1
reader recruitment. Only productive events spend 2-oxoglutarate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import linked
from runs.contributions.l07_saga import k9_free
from runs.nuclear_inventory import cell, nucleus


class NonproductivePHD(NucleosomeContact):
    source = "PMID 20023638. Borrow 2 T reader residence and 1/(U T) association."


class Kdm7Loss(Component):
    source = (
        "Q6ZMT4, PMID 20023638 K9me2 peptide Km 1.2 µM. Borrow the "
        "ratio to PHF8's 134 µM plain substrate midpoint (1 U) as a "
        "sensitivity assumption. Extend it to me1 with equal catalytic "
        "capacity. Borrow PHF8 scale and buffered O2 and Fe(II)."
    )
    enzyme: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    half = parameter((1.2 / 134) * U, within=(0.001, 1000))
    _scale = activity * enzyme * keto / (half + di + mono)
    first = cycle(
        rate=_scale * di,
        per_cycle=[move(1, di, mono), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    second = cycle(
        rate=_scale * mono,
        per_cycle=[move(1, mono, zero), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_kdm7a", U)
held = cell.stock(nucleus, "kdm7a_k4me3_k9me2", U)
released = cell.stock(nucleus, "kdm7a_formaldehyde", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, held: 0 * U, released: 0 * U}
binding = NonproductivePHD(reader=enzyme, free=linked, bound=held)
erase = Kdm7Loss(
    enzyme=enzyme, di=me2, mono=me1, zero=k9_free, keto=carbon.keto,
    succinate=carbon.succinate, gas=carbon.gas, carbon=released,
)
parts: tuple[Component, ...] = (
    binding, erase,
    RemodelerAccess(pool=linked).named("k4me3_k9me2_access"),
    RemodelerAccess(pool=enzyme).named("kdm7a_access"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional KDM7A arrival."),
    pt.degradation(enzyme, 0.25 / T, source="Assume free lifetime of 4 T as for PHF8."),
)
