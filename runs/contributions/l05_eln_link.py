"""Reactome R-HSA-2129353, PMID 16906757 and PMC7610145.
Human fibrillin fragments and tropoelastin support TG2-mediated
covalent retention. Extend this to one accessible FBN1 contact per
extracellular MAGP-1-bound precursor patch in l05_mfap2. Assume
MAGP-1 stays associated and the bond prevents escape for the pulse.
The precursor patch denotes a single reactive opportunity regardless
of aggregate size. No additional LTBP4 or FBLN5 site is created.

At equal ELN input vary active TG2. Compare return to the mobile
pool and l06_fbln5 capture. Count one MFAP2, one FBN1 amino site
and one ELN patch in either held or linked. Each link contributes
one ammonium to the same exterior pool as fibronectin crosslinking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_mfap2 import held
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgm2 import active, ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElastinRetention(Component):
    source = (
        "Borrow fibronectin TG2 bond flux at unit substrates, 0.25 U/T. "
        "Use first order in the preassociated pair and permissive calcium."
    )
    enzyme: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    link = cycle(rate=activity * enzyme * pair,
                 per_cycle=[move(1, pair, linked), form(1, ammonium)], publish_extent=True)


linked = cell.stock(cytosol, "external_mfap2_fbn1_eln_isopeptide", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("mfap2_eln_access"),
    ElastinRetention(enzyme=active, pair=held, linked=linked, ammonium=ammonium),
)
start: dict[Stock, Quantity] = {linked: 0 * U}
