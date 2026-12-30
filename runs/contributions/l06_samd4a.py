"""Compare translating SDHB templates under different Smaug1 pulses.
Each template can return from retention. Count the protein in precursor,
matrix and complex II pools. Each mature relay receives three clusters.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import translation as tr
from runs.contributions.l01_niaufx import small
from runs.contributions.l03_sdhb import sdhb
from runs.contributions.l05_cap import CapPartner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SmaugRetention(CapPartner):
    source = (
        "Q9UPU9 PMID 16221671 and PMID 34859817. Human U2OS SDHB mRNA "
        "associates with Smaug1 bodies. Assume retained templates pause "
        "new starts and released templates resume. No direct cap contact "
        "or target-specific fold change inferred. Count one effective "
        "retention site per message, 2/(U T) capture and 2 T residence."
    )


class RelayMaturation(Component):
    source = (
        "P21912, PMC10161127 and PMC4749439. Pool mitochondrial import "
        "and transit peptide removal. Assume SDHAF1-assisted loading of "
        "one transferable 2Fe2S plus one complementary donor set holding "
        "one 4Fe4S and one 3Fe4S equivalent. Do not infer insertion order. "
        "Borrow 1 T transit, 1 T unit-input loading and buffer import energy."
    )
    precursor: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    assembly: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    enter = flow(source=precursor, target=imported, rate=transit * precursor)
    mature = cycle(rate=loading * imported * assembly * cluster * complement,
                   per_cycle=[move(1, imported, loaded), spend(1, cluster), spend(1, complement)],
                   publish_extent=True)


message, sites, retained, engaged, precursor = (
    cell.stock(cytosol, name, U) for name in
    ("sdhb_mrna", "samd4a_retention_sites", "samd4a_sdhb_mrna", "sdhb_ribosomes", "sdhb_precursor")
)
apo, factor, complement = (
    cell.stock(matrix, name, U) for name in
    ("imported_apo_sdhb", "active_sdhaf1", "sdhb_4fe4s_3fe4s_donor_sets")
)
parts: tuple[Component, ...] = (
    SmaugRetention(cap=message, partner=sites, occupied=retained),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_sdhb"),
    RelayMaturation(precursor=precursor, imported=apo, assembly=factor, cluster=small,
                    complement=complement, loaded=sdhb),
    synthesis(factor, 0 * U / T, source="Optional matrix SDHAF1 delivery."),
    degradation(factor, 0.05 / T, source="Borrow ISC machinery 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, sites, retained, engaged, precursor, apo, factor, complement)
}


# SDHAF1 (UniProt A6NFY7, GO:0034553) supplies the matrix pool read by RelayMaturation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SDHAF1", factor, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
