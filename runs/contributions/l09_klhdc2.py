"""Q9Y2U9. PMID 30526872 resolves KLHDC2 recognition of the
N-terminal proteolytic fragment of USP1. Start after release from
the two-fragment assembly because UAF1 may maintain association
(PMC6329975). Leave intact USP1-UAF1 and the complementary
fragment outside this input. Compare HIF2A clearance at fixed
VHL and neddylated nuclear CUL2 with varying fragment abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_vhl import core
from runs.nuclear_inventory import cell, nucleus


class FragmentRecognition(PerRecognition):
    source = (
        "One accessible N fragment per nuclear CRL2. Borrow unit "
        "capture and donor transfer from PER1. Use 0.1/T escape "
        "as an illustrative high-retention limit. No conversion of "
        "purified peptide affinity to cellular residence."
    )


adaptor, module, ligase, client, held, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "available_klhdc2", "klhdc2_elob_eloc", "assembled_crl2_klhdc2",
        "released_usp1_nt", "klhdc2_usp1_nt", "tagged_usp1_nt",
        "proteasome_usp1_nt", "usp1_nt_peptide_equivalents",
    )
)
# Rapid ELOB/C exchange as in l04_elob. Count module, ligase and
# held in ELOB/C and KLHDC2, ligase and held in CUL2 and NEDD8.
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("klhdc2_elobc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("klhdc2_cul2"),
    FragmentRecognition(ligase=ligase, client=client, bound=held, package=nuclear_donor,
                        tagged=tagged, release=0.1 / T),
    *(Access(pool=pool).named("klhdc2_" + label + "_access")
      for pool, label in ((core, "core"), (module, "module"), (ligase, "ligase"), (held, "held"))),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_usp1_nt"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_usp1_nt"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (adaptor, module, ligase, client, held, tagged, busy, products)
}
