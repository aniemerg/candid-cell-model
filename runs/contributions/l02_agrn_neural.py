"""R-HSA-2467659. PMID 11865065 avian retinal PTPsigma and
PMID 7674377 developing chick NCAM support HS-dependent recognition.
Select neural pericellular contacts for the l06_agrn cohort. Assume
HS maturation is complete at Golgi exit and one effective accessible
patch per agrin. Pool Z isoforms only for this HS readout. Do not
move these arrivals into the separate muscle recipient scenario.

Compare receptor occupancy across neuronal transcript supply. At
fixed arrivals each bound ligand withholds one patch from the other
receptor. Treat NCAM1 and PTPRS as alternative stable surface partners
during the pulse, with no implied ternary complex or catalytic action.
Assume 1/(U T) encounter and 0.1/T release as for matrix retention,
2/T patch allocation. No measured human affinity or half-life implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_agrn import plus, minus
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuralAgrinContact(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    ncam: Stock = reads_amount(U)
    ptprs: Stock = reads_amount(U)
    adhesive: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)
    bind_ncam = cycle(rate=capture * ligand * ncam,
                      per_cycle=[move(1, ligand, adhesive), spend(1, ncam)], publish_extent=True)
    bind_ptprs = cycle(rate=capture * ligand * ptprs,
                       per_cycle=[move(1, ligand, associated), spend(1, ptprs)], publish_extent=True)
    release_ncam = cycle(rate=off * adhesive, per_cycle=[move(1, adhesive, ligand), form(1, ncam)])
    release_ptprs = cycle(rate=off * associated, per_cycle=[move(1, associated, ligand), form(1, ptprs)])


ligand, ncam, ptprs, adhesive, associated = states = tuple(
    cell.stock(cytosol, "neural_" + label, U)
    for label in ("secreted_agrn_hs", "surface_ncam1", "surface_ptprs", "agrn_ncam1", "agrn_ptprs")
)
parts: tuple[Component, ...] = (
    SurfaceDelivery(arrived=plus[-1], exposed=ligand).named("neural_agrn_zplus_delivery"),
    SurfaceDelivery(arrived=minus[-1], exposed=ligand).named("neural_agrn_zminus_delivery"),
    NeuralAgrinContact(ligand=ligand, ncam=ncam, ptprs=ptprs,
                       adhesive=adhesive, associated=associated),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
