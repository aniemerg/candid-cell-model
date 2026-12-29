"""Q8WZ19. PMID 19782033 supports Cul3-BACURD turnover of RhoA.
PMC4521042 motivates selecting GDP-RhoA. Assume an accessible
fraction at the membrane before GEF exchange. Compare Dia1-driven
actin incorporation with equal prenylated RhoA and varying KCTD13.
Tagged and occupied retain GDP. The peptide pool retains prenyl
equivalents, with no recycling of geranylgeranyl diphosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_arhgap18 import membrane, gdp
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_turnover import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhoDisposal(Component):
    source = (
        "Assume rapid solubilization after tagging and nucleotide "
        "release during processing. Borrow l09_turnover 0.75/T "
        "completion and implicit ATP budget. One GDP per client."
    )
    busy: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    release = cycle(rate=completion * busy,
                    per_cycle=[move(1, busy, peptides), form(1, slots), form(1, nucleotide)],
                    publish_extent=True)


adaptor, active, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_kctd13_sets", "active_crl3_kctd13", "tagged_rhoa_gdp",
        "proteasome_rhoa_gdp", "prenylated_rhoa_peptide_units",
    )
)
# Borrow paired CRL3 allocation, counting one competent KCTD13
# oligomer set without assigning an exact subunit count.
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_kctd13"),
    Tagging(ligase=active, donor=donor, client=membrane, tagged=tagged).named("tag_rhoa_gdp"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_rhoa_gdp"),
    RhoDisposal(busy=busy, slots=free, peptides=products, nucleotide=gdp),
    synthesis(adaptor, 0 * U / T, source="Optional KCTD13 cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T assembled CRL3 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, tagged, busy, products)}
