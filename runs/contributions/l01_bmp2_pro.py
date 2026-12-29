"""PMID 18339631. Recombinant BMP2 propeptide binds the
N-terminal FBN1 region shared with BMP7, without stable reassociation
with its own mature ligand in the reported assay. Compare matched
mature BMP2 inputs with and without accompanying propeptide release.
Follow matrix BMP7 deposition alongside receptor engagement. Count
one propeptide per occupied FBN1 and one mature dimer per cargo unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ltbp1 import LatentDeposition, mature, sites
from runs.contributions.l06_sostdc1 import bmp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProcessedBmpTwo(Component):
    source = (
        "Assume complete delivery of an already cleaved cohort "
        "containing one mature dimer and both released propeptides. "
        "One T export delay includes final vesicle transit and fusion. "
        "Use in place of direct bath input for local secretion."
    )
    cargo: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    release = cycle(rate=transit * cargo,
                    per_cycle=[move(1, cargo, ligand), form(2, domain)], publish_extent=True)


class ProdomainDeposition(LatentDeposition):
    source = (
        "Assume one exposed site per soluble fibrillin chain and "
        "stable propeptide retention on incorporation. Borrow BMP7 "
        "1/(U T) capture, 0.5/T release and 0.5/T deposition to "
        "isolate competition. Preserve the integrin epitope."
    )


cargo, domain, bound, stored = states = tuple(cell.stock(cytosol, name, U) for name in (
    "processed_bmp2_secretory_set", "external_bmp2_prodomain",
    "fbn1_bmp2_prodomain", "matrix_bmp2_prodomain",
))
parts: tuple[Component, ...] = (
    ProcessedBmpTwo(cargo=cargo, ligand=bmp2, domain=domain),
    ProdomainDeposition(chain=mature, latent=domain, bound=bound, exposed=sites, stored=stored),
    Access(pool=bound).named("fbn1_bmp2_prodomain_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
