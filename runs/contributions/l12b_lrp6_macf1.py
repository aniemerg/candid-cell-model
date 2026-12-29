"""MACF1 carries mobile Axin to dual-marked LRP6 at the surface.

UPB-O75581-Q9UPN3 (UniProtKB 2026_04, O75581 SUBUNIT: interacts with
MACF1). The record PMIDs 21375506, 18762581 and 25331957 concern LRP6
glycosylation and Caprin-2 and do not test MACF1. The MACF1 statement
on the entry traces to PMID 16815997 (Chen 2006, Genes Dev 20:1933;
mouse embryos and P19 cells): without Wnt, MACF1 associated with a
complex containing Axin, beta-catenin, GSK3B and APC. With Wnt it
appeared to take part in moving that complex to the membrane and
binding it to LRP6. Lowering MACF1 by RNA interference, or a
dominant-negative fragment with its Axin-binding region, reduced
nuclear beta-catenin and Wnt-induced TCF-dependent transcription.
Mouse observations are borrowed for the human proteins.

Consequence followed here, trafficking. Free MACF1 of l12_macf1 loads
one mobile Axin and delivers it to a dual-marked WNT:LRP6 of
l06_cdk14, forming the same Axin-retaining receptor that route makes
unaided, and MACF1 is returned. The unaided encounter stays, so
MACF1 speeds recruitment and is not strictly required, as knockdown
reduced and did not abolish signaling. More retained Axin means less
mobile Axin for the APC destruction complex, tankyrase, SMAD7 and the
other mobile-Axin users. MACF1 carrying Axin is unavailable for
CAMSAP3 end coupling.

Reconcile locations: cytoskeletal MACF1 meets Axin in the cytosol and
LRP6 at the membrane. The existing MACF1 pool is isoform 2. Isoform
dependence of the Wnt role is not resolved here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdk14 import axin, double, retained
from runs.contributions.l12_macf1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxinDelivery(Component):
    source = (
        "PMID 16815997, direction only. Assumed: one Axin per MACF1, "
        "1/(U T) loading and 2 T residence, and delivery at 2/(U T), "
        "twice the unaided 1/(U T) recruitment of l06_cdk14. The "
        "factor two is replaceable. GSK3B, APC and beta-catenin that "
        "travel with Axin are not counted, as in l06_cdk14. Cytoskeletal "
        "transport cost is lumped into the delivery rate."
    )
    carrier: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(2 / (U * T), nonnegative=True)
    load = cycle(rate=binding * carrier * scaffold,
                 per_cycle=[spend(1, carrier), spend(1, scaffold), form(1, loaded)])
    unload = cycle(rate=off * loaded,
                   per_cycle=[spend(1, loaded), form(1, carrier), form(1, scaffold)])
    deliver = cycle(rate=delivery * loaded * receptor,
                    per_cycle=[move(1, receptor, retained), spend(1, loaded), form(1, carrier)],
                    publish_extent=True)


loaded = cell.stock(cytosol, "macf1_axin", U)
# Free MACF1, mobile Axin and dual-marked LRP6 keep the policies their
# modules publish. The loaded carrier is drawn by this component alone.
parts: tuple[Component, ...] = (
    AxinDelivery(carrier=free, scaffold=axin, loaded=loaded, receptor=double,
                 retained=retained).named("l12b_macf1_axin_delivery"),
)
# Compare Axin retained on LRP6, mobile Axin for the destruction complex
# and CAMSAP3 end coupling at equal WNT3A as MACF1 varies. Count loaded in
# the MACF1 and Axin totals. Retained holds the Axin it always held.
start: dict[Stock, Quantity] = {loaded: 0 * U}
