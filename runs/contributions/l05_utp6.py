"""Q9NYH9 and PMID 34516797. Human UTP-B includes UTP6 and
UTP18. Borrow yeast modular assembly from doi:10.1038/s41598-017-03034-y
as in l06_pwp2. One UTP6 and one UTP18 per paired module. At
fixed PWP2-WDR36 vary UTP6 in place of preformed input. Follow
TBL3 incorporation and competition for the common MPP10 trimer.
Track both proteins from paired module through recycled SSU sets.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import delivery_sources
from runs import expression_sources
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_pwp2 import module
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Utp6Capture(CapPartner):
    source = "Use cap port for UTP6. Borrow PWP2 pairing of 1/(U T) and 2 T residence."


utp6 = cell.stock(nucleus, "free_utp6", U)
utp18 = cell.stock(nucleus, "free_utp18", U)
parts: tuple[Component, ...] = (
    Utp6Capture(cap=utp6, partner=utp18, occupied=module, association=1 / (U * T)),
    Access(pool=module).named("utp6_utp18_access"),
    *(rule for s, name in ((utp6, "utp6"), (utp18, "utp18")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional nuclear partner delivery."),
        degradation(s, 0.1 / T, source="Borrow free PWP2 lifetime."),
    )),
)
start: dict[Stock, Quantity] = {utp6: 0 * U, utp18: 0 * U}


# UTP6 (UniProt Q9NYH9, GO:0032040) supplies the nucleus pool read by Utp6Capture.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_utp6 = measured_lifetime("UTP6", utp6)
parts = life_utp6.renew(parts)
start.update(life_utp6.start)
expression_birth_utp6 = expression_sources.replace_supply(
    parts, "UTP6", life_utp6.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth_utp6.parts
start.update(expression_birth_utp6.start)


# Human UTP18 (UniProtKB Q9Y5J1, GO:0005634 nucleus, IDA, PMID 15199122) supplies Utp6Capture.
# Human UTP18 participates in UTP-B during nucleolar small subunit processome assembly.
# Consider each unassembled UTP18 separately before recruitment to the module. PMID 15199122
# and 34516797.
# Supply one free UTP18. The existing UTP6 binding step still precedes core assembly. Combine
# entry and attainment of competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000011260, 24.7 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 556/400 T from the UniProt chain length. Select UTP18 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "UTP18", utp18, location="nucleus", route="entry",
    resident=True, residues=556, ncpm=24.7, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
