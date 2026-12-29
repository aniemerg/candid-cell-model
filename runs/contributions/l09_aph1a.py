"""One membrane-associated NOTCH1 stub cohort after ectodomain shedding.

R03 Q96BI3 row 600860 (presenilin-1 interaction). Track the APH1A
assembly branch only. PMC2853942 and PMC4929055 caution against treating
all Notch cleavage as strictly dependent on a single subunit roster.
The folded EGF-repeat inventory is upstream of shedding and does not
establish the identity or quantity of these stubs.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_b56a import ligase
from runs.contributions.l09_spop import nuclear_slots, nuclear_donor
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NotchRelease(Component):
    source = (
        "Q96BI3. Membrane stocks indexed from cytosol. Pool PS1, PEN2 "
        "and nicastrin as complementary sets. Assume one APH1A per set, "
        "1 T assembly and cleavage at unit amounts. PMC2118676 motivates "
        "FBXW7 recognition. Lump nuclear entry and degron licensing into "
        "one 1 T delay for this selected cohort, kinase and ATP implicit."
    )
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    licensing = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=assembly * subunit * partners,
                     per_cycle=[spend(1, subunit), spend(1, partners), form(1, enzyme)])
    cut = cycle(rate=cleavage * enzyme * stub,
                per_cycle=[spend(1, stub), form(1, remnant), form(1, domain)], publish_extent=True)
    enter = flow(source=domain, target=eligible, rate=licensing * domain)


class NicdCommitment(Recognition):
    source = (
        "R-HSA-1852623, PMIDs 18094723 and 15546612. Select the "
        "competent phosphodegron cohort from both entry routes, "
        "including l05_notch3 release. One NICD1 per nuclear SCF. "
        "Borrow FEM1A 1 T unit capture and tagging with 2 T escape. "
        "Reserve FBXW7 against MYC and cyclin E until release."
    )


held = cell.stock(nucleus, "scf_fbxw7_nicd1", U)
aph1a = cell.stock(cytosol, "membrane_aph1a", U)
partners = cell.stock(cytosol, "ps1_pen2_nicastrin_sets", U)
enzyme = cell.stock(cytosol, "active_aph1a_secretase", U)
stub = cell.stock(cytosol, "notch1_s2_stub", U)
remnant = cell.stock(cytosol, "notch1_membrane_remnant", U)
domain = cell.stock(cytosol, "released_nicd1", U)
eligible = cell.stock(nucleus, "fbxw7_eligible_nicd1", U)
tagged = cell.stock(nucleus, "tagged_nicd1", U)
busy = cell.stock(nucleus, "proteasome_nicd1", U)
products = cell.stock(nucleus, "nicd1_peptide_equivalents", U)
release = NotchRelease(subunit=aph1a, partners=partners, enzyme=enzyme, stub=stub,
                       remnant=remnant, domain=domain, eligible=eligible)
parts: tuple[Component, ...] = (
    release,
    *(synthesis(s, 0.05 * U / T, source="Assume matched membrane supply.") for s in (aph1a, partners)),
    degradation(enzyme, 0.1 / T, source="Assume 10 T assembled lifetime."),
    Access(pool=held).named("fbxw7_nicd1_access"),
    NicdCommitment(free=ligase, client=eligible, complexed=held,
                   donor=nuclear_donor, tagged=tagged).named("tag_nicd1"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_nicd1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_nicd1"),
)
# One counted intracellular domain per remnant. Compare nuclear donor
# use at fixed stub and partner supplies with reduced initial APH1A.
start: dict[Stock, Quantity] = {
    aph1a: 0.5 * U, partners: 0.5 * U, enzyme: 0 * U, stub: 0.25 * U,
    held: 0 * U, remnant: 0 * U, domain: 0 * U, eligible: 0 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
