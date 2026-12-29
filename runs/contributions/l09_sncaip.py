"""Q9Y6H5. PMIDs 14506261 and 19224863. Cellular and binding
assays distinguish soluble synphilin-1 as a SIAH1 substrate from
synphilin-1A as an inhibitor. Select optional neuronal cohorts.
Track the client through shared donor commitment and finite
proteasome capacity. Compare competing soluble RPS2 disposal.
No aggregation or other synuclein pathway is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SiahInhibition(InhibitorBinding):
    source = (
        "Assume one isoform 2 per accessible ligase unit with "
        "mutually exclusive substrate occupancy. Borrow substrate "
        "1 T encounter at unit partner and 2 T residence."
    )


class SynphilinTag(Recognition):
    source = (
        "One soluble synphilin-1 per active SIAH1 unit. Borrow "
        "FEM1A 1/(U T) capture and transfer with 0.5/T release. "
        "One precharged package per commitment."
    )


enzyme, client, inhibitor, blocked, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_siah1", "soluble_synphilin1", "synphilin1a", "siah1_synphilin1a",
        "siah1_synphilin1", "tagged_synphilin1", "proteasome_synphilin1", "synphilin1_peptides",
    )
)
parts: tuple[Component, ...] = (
    SiahInhibition(inhibitor=inhibitor, partner=enzyme, bound=blocked),
    SynphilinTag(free=enzyme, client=client, complexed=held, donor=donor, tagged=tagged),
    Access(pool=enzyme).named("siah1_access"),
    Access(pool=held).named("siah1_client_access"),
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic SIAH1 cohort."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T idle ligase lifetime."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_synphilin1"),
    Process(bound=busy, free=free, products=products).named("process_synphilin1"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (enzyme, client, inhibitor, blocked, held, tagged, busy, products)
}
