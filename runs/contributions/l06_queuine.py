"""A finite cytosolic queuine pool and a Q-sensitive decoding cohort.

U and T remain arbitrary. For the exchange law alone, assume a fixed volume
with 1 U corresponding to 1 micromolar and a local scale of 100 s per T.
These are illustrative conversions, not a calibration of the common cell.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l09_turnover import Access


class TgtAssembly(Component):
    source = (
        "Q9H974, PMIDs 20354154 and 34241577. QTRT2 supplies the "
        "noncatalytic RNA contact in a 1:1 human heterodimer. Pool "
        "cytosolic and cytosol-facing sites. Assume stable pairing at "
        "2/(U T), giving 0.005 U/T at 0.05 U each, balanced with "
        "loss of 0.1 U complex at the QNG1 turnover scale. No free "
        "QTRT1 activity. The local kinetic mapping is for exchange only."
    )
    catalytic: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pairing = parameter(2 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * catalytic * adaptor,
                     per_cycle=[spend(1, catalytic), spend(1, adaptor), form(1, active)],
                     publish_extent=True)


qtrt1 = cell.stock(cytosol, "free_qtrt1", U)
qtrt2 = cell.stock(cytosol, "free_qtrt2", U)


class BaseExchange(Component):
    source = (
        "R03 CPX-6662 Identifiers and Description, one active QTRT1-QTRTD1 "
        "heterodimer, G34 exchange in cytoplasmic His/Asn tRNAs. Retain the "
        "cytosol-facing heterodimer through each exchange. "
        "Assume metal loading upon assembly. "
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
        "translocation, rapid tRNA recharge and synthetic relative rates. "
        "No specific dependence assigned to ACTB or ALDH2."
    )
    engaged: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    slow = parameter(0.5 / (U * T), nonnegative=True)
    fast = parameter(0.8 / (U * T), nonnegative=True)
    decode = flow(
        source=engaged, target=ready,
        rate=engaged * (slow * unmodified + fast * modified), publish_total=True,
    )


ready = cell.stock(cytosol, "q_sensitive_pretranslocation", U)
tgt = cell.stock(cytosol, "active_human_tgt", U)
queuine = cell.stock(cytosol, "queuine", U)
guanine = cell.stock(cytosol, "tgt_released_guanine", U)
g34 = cell.stock(cytosol, "his_asn_g34_trna", U)
q34 = cell.stock(cytosol, "his_asn_q34_trna", U)
engaged = cell.stock(cytosol, "q_sensitive_engaged", U)
product = cell.stock(cytosol, "q_sensitive_product", U)
tgt_exchange = BaseExchange(enzyme=tgt, base=queuine, substrate=g34, modified=q34, displaced=guanine)
decoding = Decoding(engaged=engaged, unmodified=g34, modified=q34, ready=ready)
parts: tuple[Component, ...] = (
    tgt_exchange, decoding, TgtAssembly(catalytic=qtrt1, adaptor=qtrt2, active=tgt),
    degradation(tgt, 0.05 / T, source="Borrow QNG1 loss. Retire both chains together."),
    *(part for subunit in (qtrt1, qtrt2) for part in (
        Access(pool=subunit).named(subunit.key.replace(".", "_") + "_assembly_access"),
        synthesis(subunit, 0.0075 * U / T, source="Balance assembly plus 0.0025 U/T idle loss."),
        degradation(subunit, 0.05 / T, source="Assume same loss rate as assembled TGT."),
    )),
)
# Synthetic pulse, initially all G34. No extra ribosomes in the reference run.
start: dict[Stock, Quantity] = {
    qtrt1: 0.05 * U, qtrt2: 0.05 * U,
    tgt: 0.1 * U, queuine: 0.5 * U, guanine: 0 * U, g34: 1 * U, q34: 0 * U,
    engaged: 0 * U, ready: 0 * U, product: 0 * U,
}


# QTRT1 (UniProt Q9BXR0, RHEA:16633) supplies the cytosol pool read by TgtAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "QTRT1", qtrt1, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# QTRT2 (UniProt Q9H974, GO:0140767) supplies the cytosol pool read by TgtAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_qtrt2 = expression_sources.replace_supply(
    parts, "QTRT2", qtrt2, route="rapid", existing_message=True,
)
parts = expression_birth_qtrt2.parts
start.update(expression_birth_qtrt2.start)
