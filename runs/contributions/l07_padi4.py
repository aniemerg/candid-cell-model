"""A calcium-competent nuclear PADI4 pulse partitions unmodified H4R3.

R-HSA-3247569. Choose PADI4 from the event title and human H4R3
evidence in PMID 15345777. PMID 16060666 H4 peptide kinetics motivate
restricting turnover to unmethylated arginine and calcium-loaded
enzyme. Leave disputed methylarginine turnover unresolved. Do not
scale PADI4 by the reported PADI2 hepatocyte abundance.

Allocate 0.5 U to the existing unmodified R3 cohort and compare
absent and 0.25 U active PADI4 with shared PRMT1 and COPRS inputs.
Follow both dimethyl products and SAM expenditure. Count citrulline
as a retained histone position unavailable for methylation, including
any DNMT3A-bound symmetric form in the total. One ammonium per
conversion joins the shared pool. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_coprs import bare
from runs.contributions.l12_upb1 import ammonium
from runs.nuclear_inventory import cell, nucleus


class H4Deimination(Component):
    source = (
        "PMID 16060666. Borrow PADI2 dilute 0.5/T at unit active "
        "enzyme and full substrate exposure. Assume rapid ammonium "
        "exchange and no reversal over the pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    convert = cycle(rate=activity * enzyme * substrate,
                    per_cycle=[move(1, substrate, product), form(1, nitrogen)],
                    publish_extent=True)


active = cell.stock(nucleus, "calcium_loaded_padi4", U)
modified = cell.stock(nucleus, "h4_citrulline_3", U)
start: dict[Stock, Quantity] = {active: 0 * U, modified: 0 * U}
parts: tuple[Component, ...] = (
    H4Deimination(enzyme=active, substrate=bare, product=modified, nitrogen=ammonium),
    pt.synthesis(active, 0 * U / T, source="Optional active nuclear PADI4 cohort."),
    pt.degradation(active, 0.1 / T, source="Borrow nuclear PRMT5 10 T mean residence."),
)
