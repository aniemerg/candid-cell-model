"""A finite cytosolic queuine pool and a Q-sensitive decoding cohort.

U and T remain arbitrary. For the exchange law alone, assume a fixed volume
with 1 U corresponding to 1 micromolar and a local scale of 100 s per T.
These are illustrative conversions, not a calibration of the common cell.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BaseExchange(Component):
    source = (
        "R03 CPX-6662 Identifiers and Description, one active QTRT1-QTRTD1 "
        "heterodimer, G34 exchange in cytoplasmic His/Asn tRNAs. Pool the "
        "cytosol-facing enzyme at fixed abundance over this short pulse, "
        "absorbing assembly, metal loading and balanced protein turnover. "
        "PMC3124622 human TGT queuine kinetics table, purified enzyme at "
        "saturating tRNA, Km 0.26 micromolar, kcat 0.0082/s. Borrow the "
        "0.34 micromolar tyrosyl tRNA Km summarized in PMC4425180 as a "
        "proxy for this cohort. Independent saturation and negligible "
        "reverse exchange are assumptions."
    )
    enzyme: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    turnover = parameter(0.82 / T, nonnegative=True)
    exchange = cycle(
        rate=turnover * enzyme * base / (base + 0.26 * U)
        * substrate / (substrate + 0.34 * U),
        per_cycle=[spend(1, base), spend(1, substrate), form(1, modified), form(1, displaced)],
        publish_extent=True,
    )


class Decoding(Component):
    source = (
        "Tuorto et al., PMC6138434 Fig 3, human HeLa ribosome profiling. "
        "Increased occupancy at Q-decoded codons during queuine depletion "
        "motivates slower transit for a sensitive cohort. No stall or "
        "damage assigned. Assume a single limiting decoding step before "
        "completion, rapid tRNA recharge and synthetic relative rates. "
        "No specific dependence assigned to ACTB or ALDH2."
    )
    engaged: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    slow = parameter(0.5 / (U * T), nonnegative=True)
    fast = parameter(0.8 / (U * T), nonnegative=True)
    finish = cycle(
        rate=engaged * (slow * unmodified + fast * modified),
        per_cycle=[spend(1, engaged), form(1, free), form(1, product)],
        publish_extent=True,
    )


tgt = cell.stock(cytosol, "active_human_tgt", U)
queuine = cell.stock(cytosol, "queuine", U)
guanine = cell.stock(cytosol, "tgt_released_guanine", U)
g34 = cell.stock(cytosol, "his_asn_g34_trna", U)
q34 = cell.stock(cytosol, "his_asn_q34_trna", U)
engaged = cell.stock(cytosol, "q_sensitive_engaged", U)
product = cell.stock(cytosol, "q_sensitive_product", U)
tgt_exchange = BaseExchange(enzyme=tgt, base=queuine, substrate=g34, modified=q34, displaced=guanine)
decoding = Decoding(engaged=engaged, unmodified=g34, modified=q34, free=tr.free, product=product)
parts: tuple[Component, ...] = (tgt_exchange, decoding)
# Synthetic pulse, initially all G34. No extra ribosomes in the reference run.
start: dict[Stock, Quantity] = {
    tgt: 0.1 * U, queuine: 0.5 * U, guanine: 0 * U, g34: 1 * U, q34: 0 * U,
    engaged: 0 * U, product: 0 * U,
}
