"""Q9H0B8 CRISPLD2 (LGL1). The cargo is the protein itself: where it
enters the secretory inventory, where it leaves, and what it borrows.

PMID 12880386 (rat fetal lung fibroblasts and distal epithelium):
lgl1 is a secreted glycoprotein with a signal peptide, seen in ER
and Golgi, stable by pulse-chase with an 11.5 h half-life, and
taken up by late-gestation distal lung epithelial cells. PMID
25480331 (human MRC5 fetal lung fibroblasts): secreted LGL1 supports
epithelial migration and matrix gene expression. Glycosaminoglycan
binding is GO:0005539 by phylogenetic inference only (IBA), so the
heparan sulfate hold below is assumed, not measured.

Coded here: new CRISPLD2 enters the ER, takes a slot of the shared
COPII capacity, reaches the Golgi and is released outside. Outside
it sits reversibly on surface SDC1 heparan sulfate, a contact that
nexin, FGF2, collagen and fibronectin also use, or is taken up and
lost. So supply raises COPII demand for other cargo and occupies HS
contacts; uptake removes it from the outside pool. Signalling to
migration or matrix genes has no identified receptor and is not
coded. Lipid ligand binding is outside this cell. ER arrival is
conditional at zero. Count CRISPLD2 across ER, coated, outbound,
Golgi, outside, HS-held and internalized forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_sdc1 import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecretionAndUptake(Component):
    source = (
        "PMID 12880386. Assume 1 T mean Golgi residence before release. "
        "Uptake was seen only in late-gestation distal epithelium, so "
        "its rate is 0/T by default and is switched on for an importing "
        "cell. Receptor not identified. HS-held protein is not taken up "
        "here; that choice is assumed and replaceable."
    )
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    internalized: Stock = reads_amount(U)
    exit = parameter(1 / T, nonnegative=True)
    uptake = parameter(0 / T, nonnegative=True)
    secrete = flow(source=golgi, target=outside, rate=exit * golgi, publish_total=True)
    swallow = flow(source=outside, target=internalized, rate=uptake * outside, publish_total=True)


class HsHold(MatrixContact):
    source = (
        "GO:0005539 IBA only. Assume one CRISPLD2 per effective SDC1 "
        "HS contact, 1/(U T) encounter and 2 T residence as for the "
        "nexin hold of l02_serpine2. SDC1 stands for surface HS "
        "proteoglycan in general. No affinity measured."
    )


er, loaded, outbound, golgi, outside, held, internalized = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_crispld2", "copii_crispld2", "outbound_crispld2", "golgi_crispld2",
        "external_crispld2", "sdc1_hs_crispld2", "internalized_crispld2",
    ))
# 11.5 h pulse-chase half-life, rat fetal lung fibroblasts, whole
# labelled protein. Borrowed for the free outside form on the 10 min/T
# sensitivity mapping l02_dnajc3 uses. A proxy, not a measured
# extracellular lifetime.
loss = 0.693147 / (11.5 * 6)
parts: tuple[Component, ...] = (
    Access(pool=outside).named("l02_crispld2_outside_access"),
    Budding(cargo=er, capacity=coat, loaded=loaded, outbound=outbound,
            arrived=golgi).named("l02_crispld2_export"),
    SecretionAndUptake(golgi=golgi, outside=outside,
                       internalized=internalized).named("l02_crispld2_secretion"),
    HsHold(receptor=surface, matrix=outside, bound=held).named("l02_crispld2_sdc1_hs"),
    synthesis(er, 0 * U / T, source="Conditional CRISPLD2 translocation into the ER."),
    degradation(outside, loss / T, source="Rat fibroblast pulse-chase proxy as above."),
    degradation(internalized, 0.1 / T, source="Assume a 10 T lysosomal lifetime after uptake."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
