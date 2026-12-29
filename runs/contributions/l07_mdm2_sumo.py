"""A reversible use of nuclear UBC9-SUMO2 and UBC9-SUMO3.

R-HSA-2997706 and PMID 21900752. Mammalian cell association data
support binding-dependent facilitation by MDM2. Treat the transient
encounter as rapid without assigning RING catalysis. Resolve one
effective tag per free p53 set as in nuclear donor accounting. Hold
modified sets outside the free stock until editing. No target gene
response, degradation change or fate inferred from this approximation.

At matched free clients compare equal total SUMO allocated to mature
SUMO2 or SUMO3. Follow charged E2 remaining for RXRalpha. Each conjugate
counts one client and one SUMO. Transfer returns discharged UBC9 and
editing releases the matching mature paralog for E1 reuse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_sumo2 as two, l10_sumo3 as three
from runs.contributions.l07_jup import p53
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_arf import free, mdm
from runs.contributions.l09_pias4 import VhlSumoylation
from runs.nuclear_inventory import cell, nucleus


class MdmFacilitation(VhlSumoylation):
    source = "PMID 21900752. Borrow PIAS4 1/(U² T) scale equally for both charged E2 forms."


class ParalogReturn(Sin3aReset):
    source = "Assume common SENP6 access as for RXRalpha with 1/(U T) editing. Water buffered."


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
for name, pool in (("sumo2", two), ("sumo3", three)):
    tagged = cell.stock(nucleus, "p53_sets_" + name, U)
    start[tagged] = 0 * U
    parts += (
        MdmFacilitation(ligase=mdm, donor=pool.charged, discharged=free,
                        client=p53, modified=tagged).named("mdm2_p53_" + name),
        ParalogReturn(protease=pool.senp6, tagged=tagged, plain=p53,
                      sumo=pool.mature).named("p53_release_" + name),
    )
