"""RE-8848246. DBI and ACBD7 hold long-chain acyl-CoA away from CPT1.

Reactome R-HSA-8848246 in Mitochondrial Fatty Acid Beta-Oxidation has
DBI and ACBD7 binding medium- and long-chain acyl-CoA, citing PMIDs
24080521 and 17953517; the event itself was read from the queue record,
not the papers. The acyl-CoA binding proteins are carriers, not
enzymes: the ester they hold is not free.

This cell makes cytosolic palmitoyl-CoA in l03_bbox1 and lets CPT1
transfer it to carnitine for the shuttle, with a published split of the
free ester among its consumers, which include the sphingoid base step
of l01_kdsr and the acylation steps of l01_ckap4_acyl and l01_rhoj.
Nothing buffered it.

Here free carrier binds the cytosolic ester reversibly and releases it
again, keeping the ester intact. Another component sees the free pool,
and with it CPT1 acylcarnitine formation, the carnitine shuttle and
matrix beta oxidation, fall while carrier is abundant, and recover as
the carrier lets go; the same buffering reaches every other consumer of
that pool through its existing share. With the ester scarce, most of
the carrier sits free.

One lumped carrier stands for DBI and ACBD7 together, since the event
lists them as alternatives for the same binding and this cell has
neither protein elsewhere. Chain-length selectivity, the medium-chain
esters and any membrane or nuclear role of DBI are not represented.
Esters are conserved: bound plus free is constant apart from the
reactions that already consume the free form. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcylCoaBuffering(Component):
    source = (
        "Reactome R-HSA-8848246 for the binding and its partners; it "
        "gives no affinity in these units and the cited papers were not "
        "read. Assumed: one ester per carrier, 1/(U T) capture and a "
        "2 T hold, the reversible-contact scale used elsewhere in this "
        "cell, so about two thirds of a unit of carrier is loaded at "
        "unit free ester. The ester is returned unchanged; nothing is "
        "hydrolysed here."
    )
    carrier: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * carrier * ester,
                 per_cycle=[spend(1, carrier), move(1, ester, loaded)], publish_extent=True)
    leave = cycle(rate=off * loaded,
                  per_cycle=[move(1, loaded, ester), form(1, carrier)], publish_extent=True)


free = cell.stock(cytosol, "free_acyl_coa_binding_protein", U)
loaded = cell.stock(cytosol, "acyl_coa_binding_protein_palmitoyl_coa", U)
parts: tuple[Component, ...] = (
    AcylCoaBuffering(carrier=free, ester=acyl_c, loaded=loaded).named("l03b_dbi_acyl_coa_buffering"),
    Access(pool=free).named("l03b_free_acbp_access"),
    Access(pool=loaded).named("l03b_loaded_acbp_access"),
    synthesis(free, 0.05 * U / T, source="Assume expression balancing loss at one unit of free carrier."),
    degradation(free, 0.05 / T, source="Assumed 20 T lifetime, the scale used for other small cytosolic carriers here."),
)
# Cytosolic palmitoyl-CoA keeps its share with its owner in l03_bbox1.
# Illustrative: at a fixed ester supply vary the carrier and compare
# acylcarnitine formation, matrix beta oxidation and the sphingoid base
# step of l01_kdsr.
start: dict[Stock, Quantity] = {free: 1 * U, loaded: 0 * U}
