"""R-HSA-1482548, 1-acyl LPA acylated to PA by AGPAT5 at the outer
mitochondrial membrane. l10_gpat2 makes that LPA and then acylates it
with an effective activity attributed to GPAT2 itself, stating that
this does not establish a second catalytic site. AGPAT5 (Q9NUQ2) is the
enzyme Reactome assigns to the step, and this names it.

Enzyme and molecular form: active AGPAT5 on the cytosolic face of the
outer mitochondrial membrane, acting on 1-arachidonoyl LPA, the species
l10_gpat2 supplies, with arachidonoyl-CoA as donor (l01_fads1, shared
with LPCAT3 and the GPAT2 steps) and one free CoA released per transfer.
What distinguishes the changed form downstream: LPA carries one acyl
chain and stays a lysolipid, while PA carries two and joins the outer
mitochondrial phosphatidate of l12_rmdn3, which RMDN3 hands across to
the inner membrane for cardiolipin synthesis (l03_crls1). So the acyl
transfer, not the LPA, is what reaches cardiolipin.

The lumped GPAT2-associated route stays in place as an alternative. It
scales with GPAT2, whose supply is off by default for a tissue-restricted
cohort, so with AGPAT5 supplied the named enzyme carries the step and
nothing is counted twice; supplying both compares the two readings.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_naa80 import coa
from runs.contributions.l10_gpat2 import lpa
from runs.contributions.l11_gpat4 import GlycerolAcylation
from runs.contributions.l12_rmdn3 import outer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OuterMembraneAcylation(GlycerolAcylation):
    source = (
        "Reactome R-HSA-1482548 places AGPAT5 (Q9NUQ2) at the outer "
        "mitochondrial membrane for this step, with PMID 21173190 "
        "(Prasad 2011) as its reference: human AGPAT5 complements the "
        "yeast acyltransferase and is active in mitochondria, as "
        "recalled and not re-read here, with no rate usable here. "
        "Borrowed: the dilute 1/(U U T) transfer of GPAT4 and GPAT3, "
        "the same coefficient the lumped GPAT2-associated step in "
        "l10_gpat2 already uses, so the two differ only in which "
        "enzyme amount drives them. Assumed: one donor and one "
        "acceptor per transfer with the enzyme retained, and no "
        "preference among acyl-CoA donors, so the arachidonoyl donor "
        "of that module is kept and each new PA holds two C20:4. "
        "AGPAT5 activity at other membranes is left out, not set to "
        "zero: only the outer mitochondrial pool exists here."
    )


# Owned here: active AGPAT5 only. The LPA acceptor keeps its owner
# (l10_gpat2), where its policy is added with this change; arachidonoyl-CoA
# keeps l01_fads1 with its acyl_access share, free CoA keeps l01_naa80, and
# the outer phosphatidate keeps l12_rmdn3.
active = cell.stock(cytosol, "outer_mitochondrial_agpat5", U)
parts: tuple[Component, ...] = (
    OuterMembraneAcylation(active=active, donor=acyl, acceptor=lpa, product=outer,
                           released=coa).named("l06_agpat5_outer_acylation"),
    synthesis(active, 0.05 * U / T, source=(
        "Assume balanced supply at 1 U active enzyme, as for GPAT4 and "
        "LPCAT3. AGPAT5 is broadly expressed, unlike the GPAT2 cohort."
    )),
    degradation(active, 0.05 / T, source="Borrow the 20 T GPAT4 mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
