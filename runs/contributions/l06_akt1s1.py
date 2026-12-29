"""Compare available surface mTORC1 and 4E-BP1 access across matched
AKT1S1 pulses. Include occupied mRNA in transcript totals and docked
PRAS40 in both its own and the mTORC1 balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_mir132 as risc, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_gator import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Akt1s1Target(risc.Mecp2Target):
    source = (
        "Reactome 99 R-HSA-9982562, PMID 36291816. Assume one effective "
        "AGO2:miR-142-3p:TNRC6C per repressed transcript. Borrow miR-132 "
        "unit-input capture, 1 T release and 0.25/T guide turnover. "
        "Keep existing elongation commitments intact."
    )


class Pras40Binding(CapPartner):
    source = (
        "PMID 17510057 supports substrate competition on mTORC1. "
        "Assume newly produced PRAS40 is binding competent, one per "
        "active surface unit. Approximate occupied sites as unavailable "
        "until release. Borrow 2/(U T) binding and 0.5/T release. "
        "Restrict to a short pulse without phosphorylation of PRAS40."
    )


message, guide, loaded, held, engaged, protein, bound = (
    cell.stock(cytosol, name, U) for name in (
        "akt1s1_mrna", "mir142_3p", "ago2_mir142_3p", "akt1s1_ago2_tnrc6c_mir142_3p",
        "akt1s1_ribosomes", "free_pras40", "pras40_surface_mtorc1",
    )
)
parts: tuple[Component, ...] = (
    Akt1s1Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                 message=message, bound=held),
    Access(pool=loaded).named("mir142_3p_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_akt1s1"),
    Pras40Binding(cap=active, partner=protein, occupied=bound),
    Access(pool=protein).named("pras40_access"),
    degradation(protein, 0.05 / T, source="Borrow TSC 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, guide, loaded, held, engaged, protein, bound)}
