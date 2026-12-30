"""Track a finite nuclear cohort already monomethylated at DNMT1 K142.

R03 A8MW92 identifies PHF20L1. Human-cell reader protection experiments
PMC3961655 motivate reversible protection. PMC5915600 Fig 6f links
L3MBTL3 and CRL4–DCAF5 to K142-dependent DNMT1 ubiquitylation in 293
cells. Approximate mutual exclusion, omitting cell-cycle control and LSD1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_crbn import Assembly, cul4a, ddb1
from runs.contributions.l09_spop import nuclear_slots, nuclear_donor, Tagging
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Protection(Component):
    source = (
        "PMC3961655. Assume one competent PHF20L1 per marked DNMT1. "
        "Choose 1 T association at 1 U and 2 T residence so exposure "
        "can change over the 4 T comparison. Bound reader is protected."
    )
    reader: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * reader * exposed,
                 per_cycle=[spend(1, reader), spend(1, exposed), form(1, protected)])
    unbind = cycle(rate=release * protected,
                   per_cycle=[spend(1, protected), form(1, reader), form(1, exposed)])


reader = cell.stock(nucleus, "available_phf20l1", U)
exposed = cell.stock(nucleus, "dnmt1_k142me1", U)
protected = cell.stock(nucleus, "phf20l1_dnmt1", U)
receptor = cell.stock(nucleus, "l3mbtl3_dcaf5", U)
active = cell.stock(nucleus, "active_crl4a_dcaf5", U)
tagged = cell.stock(nucleus, "tagged_dnmt1", U)
busy = cell.stock(nucleus, "proteasome_dnmt1", U)
products = cell.stock(nucleus, "dnmt1_peptide_equivalents", U)
# Assume preassociated recognition units on the CUL4A branch. Borrow
# CRBN assembly and SPOP tagging scales. No CUL4B exclusion inferred.
assembly = Assembly(scaffold=cul4a, adaptor=ddb1, receptor=receptor, active=active).named("assemble_dcaf5")
shield = Protection(reader=reader, exposed=exposed, protected=protected)
tagging = Tagging(ligase=active, donor=nuclear_donor, client=exposed, tagged=tagged).named("tag_dnmt1")
parts: tuple[Component, ...] = (
    assembly, shield, tagging,
    Access(pool=reader).named("phf20l1_access"), Access(pool=exposed).named("dnmt1_access"),
    synthesis(reader, 0.05 * U / T, source="Assume replacement at 0.5 U free reader."),
    synthesis(receptor, 0.05 * U / T, source="Assume half the CRBN input."),
    *(degradation(s, 0.1 / T, source="Borrow CRBN 10 T lifetime.") for s in (reader, active)),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_dnmt1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_dnmt1"),
)
# Compare shield.binding off at equal exposed pulse. Count protected
# DNMT1 with exposed, tagged, occupied and peptide equivalents.
start: dict[Stock, Quantity] = {
    reader: 0.5 * U, exposed: 0.5 * U, protected: 0 * U, receptor: 0.5 * U,
    active: 0 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U,
}


# PHF20L1 (UniProt A8MW92) supplies the nucleus pool read by Protection.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PHF20L1", reader, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
