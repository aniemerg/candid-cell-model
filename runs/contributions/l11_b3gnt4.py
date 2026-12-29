"""Brain-enriched extension competes with FUT6 and GAL3ST2 capping.

At fixed LacNAc input compare capped ends and B4GALT1 recapture.
Include capped forms in the end count. Each B3GNT2 or B3GNT4 event
incorporates one GlcNAc and releases one luminal UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_b3gnt2 import ChainExtension
from runs.contributions.l12_lactose import modified, site
from runs.protein_turnover import degradation, synthesis


class NeuralExtension(ChainExtension):
    source = (
        "Q9C0J1 RHEA:14389. PMID 11042166 recombinant human enzymes "
        "on type 2 oligosaccharides and brain-enriched B3GNT4 expression. "
        "Borrow B3GNT2 dilute transfer rate of 1/T at unit inputs for "
        "the same accessible LacNAc ends. Chain length unresolved, metal "
        "and H+ buffered. Use GAL3ST2 terminal allocation."
    )


active = golgi_stock("active_b3gnt4")
parts: tuple[Component, ...] = (
    NeuralExtension(active=active, donor=lumen, lacnac=modified, acceptor=site, released=udp),
    synthesis(active, 0 * U / T, source="Optional neural cohort."),
    degradation(active, 0.05 / T, source="Borrow B3GNT2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
