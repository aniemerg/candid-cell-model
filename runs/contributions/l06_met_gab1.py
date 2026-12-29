"""OmniPath P14210 to Q13480, PMID 26706435. HGF is ligand.
At matched HGF and NGF-activated TrkA compare p85 docking and
PIP3 production over SRPX2 input. Preserve GAB1 across free,
phosphorylated and PI3K-bound states. Charge one ATP for marking
separately from MET activation and each downstream lipid event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_pik3r1 as gab
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_srpx2 import marked


class MetGabSignal(Component):
    source = (
        "PMC3471683 HGF-activated MET recruitment and tyrosine "
        "phosphorylation of GAB1 enables p85 binding. Use intact "
        "GAB1 and the direct docking branch. Assume transient "
        "recruitment with rapid release into the shared p85-competent "
        "pool. One representative mark, no specific residue. "
        "Match TrkA unit-input 1/T under dilute adaptor load."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=priming * receptor * adaptor * atp,
                 per_cycle=[move(1, adaptor, site), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    MetGabSignal(receptor=marked, adaptor=gab.adaptor, site=gab.site, atp=gab.atp_c, adp=gab.adp_c),
    Access(pool=gab.adaptor).named("available_gab1_access"),
)
start: dict[Stock, Quantity] = {}
