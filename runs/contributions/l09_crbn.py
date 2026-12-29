"""Finite nuclear DDB1 and CRBN can enter either CRL4 assembly.

CPX-2762, inferred 1:1:1:1 roster. Each scaffold includes RBX1.
Fischer et al. PMC4423819 used CRL4A–CRBN in human protein array
ubiquitination and reported MEIS2 stabilization in cells. That assay does
not establish CUL4B specificity. Assume equal activity as a replaceable
hypothesis. Set tag_b.transfer to zero to isolate sequestration by CUL4B.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_spop as n, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = (
        "CPX-2762 Complex properties: DDB1 bridges cullin and receptor. "
        "Assume preactivated cullin–RBX1 and rapid intermediate binding. "
        "Pool recruitment as a single event taking 1 T at unit partners. "
        "Assemblies retire together without recycling during this pulse."
    )
    scaffold: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * scaffold * adaptor * receptor,
        per_cycle=[spend(1, scaffold), spend(1, adaptor), spend(1, receptor), form(1, active)],
        publish_extent=True,
    )


cul4a = cell.stock(nucleus, "cul4a_rbx1", U)
cul4b = cell.stock(nucleus, "cul4b_rbx1", U)
ddb1 = cell.stock(nucleus, "available_ddb1", U)
crbn = cell.stock(nucleus, "available_crbn", U)
a = cell.stock(nucleus, "crl4a_crbn", U)
b = cell.stock(nucleus, "crl4b_crbn", U)
client = cell.stock(nucleus, "meis2", U)
tagged = cell.stock(nucleus, "tagged_meis2", U)
occupied = cell.stock(nucleus, "proteasome_meis2", U)
products = cell.stock(nucleus, "meis2_peptide_equivalents", U)
assemble_a = Assembly(scaffold=cul4a, adaptor=ddb1, receptor=crbn, active=a).named("assemble_crl4a_crbn")
assemble_b = Assembly(scaffold=cul4b, adaptor=ddb1, receptor=crbn, active=b).named("assemble_crl4b_crbn")
tag_a = n.Tagging(ligase=a, donor=n.nuclear_donor, client=client, tagged=tagged).named("meis2_a")
tag_b = n.Tagging(ligase=b, donor=n.nuclear_donor, client=client, tagged=tagged).named("meis2_b")
delivery = Delivery(extracted=tagged, available=n.nuclear_slots, occupied=occupied).named("deliver_meis2")
processing = p.Process(bound=occupied, free=n.nuclear_slots, products=products).named("process_meis2")
partners = (cul4a, cul4b, ddb1, crbn)
parts: tuple[Component, ...] = (
    assemble_a, assemble_b, tag_a, tag_b, delivery, processing,
    *(p.Access(pool=s).named("access_" + s.key.replace(".", "_")) for s in (*partners, client)),
    *(synthesis(s, 0.1 * U / T, source="Assume delivery of 10% of initial supply per T.")
      for s in (ddb1, crbn)),  # Both scaffolds now supplied via l09_dcun1d4.
    *(degradation(s, 0.1 / T, source="Assume assembled lifetime 10 T as for CRL3.") for s in (a, b)),
)
# Equal arms competing for limiting DDB1 and CRBN. Optional MEIS2 pulse.
start: dict[Stock, Quantity] = {
    **{s: 1 * U for s in partners}, a: 0 * U, b: 0 * U, client: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
