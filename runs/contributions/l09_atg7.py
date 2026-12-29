"""One pool of ATG7 active sites feeds both conjugation pathways.

R03 O95352 row 86895 GO:0006497 IDA. Noda et al., Mol Cell 2011
(PII S1097276511007684), structural and biochemical work on yeast
Atg7: borrow activation before E2 transfer, not species-specific rates.
Count active sites in assembled dimers. Assume independent sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Activation(Component):
    source = (
        "Assume one ATP to AMP and PPi per activation, with no abort. "
        "Pool ATG3 transfer for LC3, and ATG10 transfer plus ATG5 and "
        "ATG16L1 recruitment for ATG12. Assume excess downstream partners. "
        "Equal assumed 1 T activation and transfer times at unit inputs "
        "isolate competition without assigning a preferred substrate."
    )
    site: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    load = cycle(
        rate=efficiency * site * modifier * atp,
        per_cycle=[spend(1, site), spend(1, modifier), spend(1, atp),
                   form(1, occupied), form(1, nucleotide), form(1, diphosphate)],
        publish_extent=True,
    )
    handoff = cycle(
        rate=transfer * occupied,
        per_cycle=[spend(1, occupied), form(1, site), form(1, product)],
        publish_extent=True,
    )


site = cell.stock(cytosol, "free_atg7_sites", U)
lc3 = cell.stock(cytosol, "activation_ready_lc3", U)
bound8 = cell.stock(cytosol, "atg7_lc3", U)
bound12 = cell.stock(cytosol, "atg7_atg12", U)
activate8 = Activation(site=site, modifier=lc3, occupied=bound8, product=ph.charged,
                       atp=atp_c, nucleotide=amp, diphosphate=ppi).named("activate_lc3")
activate12 = Activation(site=site, modifier=ph.precursor, occupied=bound12, product=ph.active,
                        atp=atp_c, nucleotide=amp, diphosphate=ppi).named("activate_atg12")
parts: tuple[Component, ...] = (
    activate8, activate12, Access(pool=site).named("atg7_access"),
    synthesis(site, 0.05 * U / T, source="Assume replacement at 0.5 U free sites."),
    degradation(site, 0.1 / T, source="Assume 10 T free lifetime, occupied sites protected."),
)
# Synthetic pulse matching the initial ATG3 charge. Site plus both
# intermediates changes only through effective supply and loss.
start: dict[Stock, Quantity] = {site: 0.5 * U, lc3: 1 * U, bound8: 0 * U, bound12: 0 * U}
