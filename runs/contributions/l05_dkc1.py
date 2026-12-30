"""O60832, PMID 15044956. Human H/ACA core formation with NOP10
bridging dyskerin and NHP2. Count sets for one guide as in l06_naf1,
without assuming one copy per RNA. Assume capture protects the paired
intermediate from orphan loss until the trimer enters existing core
turnover. At fixed NOP10 compare NHP2 supply, intermediate accumulation
and SNORA13-dependent U1248 modification. Count each protein through
free core, escort, pre-RNP and active guide, including retired amounts.

PMID 35579278 EV2 Tab3 primary hepatocyte estimates (200k DKC1 and
148k NHP2 copies/cell) include other guide complexes and do not set
the free ratio. Use equal unit availability for a matched baseline.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.contributions.l06_naf1 import core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CoreAssembly(Component):
    source = (
        "Borrow 1 T second encounter at unit NHP2. Choose pairing "
        "to replace the former 0.11 U/T intact core supply."
    )
    dkc1: Stock = reads_amount(U)
    nop10: Stock = reads_amount(U)
    nhp2: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    pairing = parameter(0.11 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=pairing * dkc1 * nop10,
                 per_cycle=[move(1, dkc1, pair), spend(1, nop10)])
    complete = cycle(rate=binding * pair * nhp2,
                     per_cycle=[move(1, pair, core), spend(1, nhp2)], publish_extent=True)


# UniProtKB O60832, PMID 19383767. Resolve a soluble DKC1 precursor
# before H/ACA core assembly. The site of first SHQ1 contact is uncertain.
# Use one effective 1/T delivery step, eligible only after SHQ1 release.
preimport_dkc1 = cell.stock(cytosol, "dkc1_before_nuclear_import", U)
dkc1, nop10, nhp2, pair = (
    cell.stock(nucleus, name, U) for name in
    ("free_dkc1", "free_nop10", "free_nhp2", "dkc1_nop10")
)
parts: tuple[Component, ...] = (
    CoreAssembly(dkc1=dkc1, nop10=nop10, nhp2=nhp2, pair=pair, core=core).named("dkc1_coreassembly"),
    *(part for name, subunit in (("dkc1", dkc1), ("nop10", nop10), ("nhp2", nhp2))
      for part in (
          Access(pool=subunit).named(name + "_assembly_access"),
          synthesis(preimport_dkc1 if subunit is dkc1 else subunit, 0.31 * U / T,
                    source="Balance capture plus free loss at 1 U."),
          degradation(subunit, 0.2 / T, source="Assume twice the assembled core loss rate."),
      )),
)
start: dict[Stock, Quantity] = {dkc1: 1 * U, nop10: 1 * U, nhp2: 1 * U, pair: 0.11 * U}


# NHP2 (UniProt Q9NX24, GO:0003730) supplies the nucleus pool read by CoreAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NHP2", nhp2, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# NOP10 (UniProt Q9NPE3, GO:0005697) supplies the nucleus pool read by CoreAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_nop10 = expression_sources.replace_supply(
    parts, "NOP10", nop10, route="nuclear", existing_message=True,
)
parts = expression_birth_nop10.parts
start.update(expression_birth_nop10.start)


# The group retains one original supply per protein. Only DKC1 passes
# through this precursor. Match 0.31 U/T of nominal delivery at the start,
# with the nuclear 1 U pool and existing nuclear turnover unchanged.
dkc1_delivery = expression_sources.Delivery(
    incoming=preimport_dkc1, ready=dkc1,
).named("dkc1_nuclear_delivery")
parts = (*parts, Access(pool=preimport_dkc1).named("dkc1_preimport_access"), dkc1_delivery)
start[preimport_dkc1] = 0.31 * U
