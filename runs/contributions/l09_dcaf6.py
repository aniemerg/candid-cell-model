"""Q58WW2. PMID 28212551, human prostate cell interaction and
turnover assays. Transfer the DDB2 displacement mechanism to a
conditional ligand-occupied nuclear AR cohort. Follow unmarked AR
available for RNF6 and PIAS1. Keep degradative ubiquitin separate
from the existing RNF6 signal. No direct promoter output inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_crbn import Assembly, cul4a, ddb1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_rnf6 import client
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ReceptorReplacement(Component):
    source = (
        "One DCAF6 for one DDB2, preserving CUL4A-RBX1 and DDB1. "
        "Assume rapid exchange in 1 T at unit DCAF6 and negligible "
        "back exchange over the pulse. Only DDB2 directs AR disposal."
    )
    ddb: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    replaced: Stock = reads_amount(U)
    swap = parameter(1 / (U * T), nonnegative=True)
    exchange = cycle(rate=swap * ddb * incoming,
                     per_cycle=[spend(1, ddb), spend(1, incoming), form(1, replaced), form(1, free)],
                     publish_extent=True)


ddb2, dcaf6, active, protected, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "available_ddb2", "available_dcaf6", "crl4a_ddb2", "crl4a_dcaf6",
        "ddb2_tagged_ar", "proteasome_ar", "ar_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    *(Assembly(scaffold=cul4a, adaptor=ddb1, receptor=r, active=s).named("assemble_crl4a_" + label)
      for r, s, label in ((ddb2, active, "ddb2"), (dcaf6, protected, "dcaf6"))),
    ReceptorReplacement(ddb=active, free=ddb2, incoming=dcaf6, replaced=protected),
    Access(pool=active).named("crl4a_ddb2_access"),
    Access(pool=dcaf6).named("dcaf6_access"),
    *(synthesis(s, 0 * U / T, source="Optional nuclear receptor subunit pulse.")
      for s in (ddb2, dcaf6)),
    *(degradation(s, 0.1 / T, source="Borrow CRBN assembled lifetime of 10 T.")
      for s in (active, protected)),
    Tagging(ligase=active, donor=nuclear_donor, client=client, tagged=tagged).named("ddb2_tag_ar"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_ddb2_ar"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_ddb2_ar"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ddb2, dcaf6, active, protected, tagged, busy, products)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=ddb2).named("bl_l09_dcaf6_ddb2_access"),
)
