"""R-HSA-9914537. Select alternative extracellular ligands already
bound to DAG1 on the muscle sarcoglycan complex (PMIDs 8627307,
10022829). Follow the same ligand-first route as laminin-211 in
l12_dystrophin. Read cortical filament as track availability and
hold one dystrophin per anchored DAG1. No added actin monomers.

Count one ligand and one surface pair through each anchored state.
At fixed linker and filament, more perlecan can reduce the fraction
of agrin held away from LRP4 and laminin held away from nidogen.
Assume accessibility returns upon dystrophin release.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_agrn_dag1 import bound_plus, bound_minus
from runs.contributions.l02_hspg2 import bound
from runs.contributions.l12_dystrophin import ActinAnchor, linker, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DGCPartnerAccess(Component):
    source = "Assume two turnovers/T for ligand loss or anchoring and shared dystrophin access."
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


parts: tuple[Component, ...] = (DGCPartnerAccess(pool=linker).named("dgc_linker_access"),)
start: dict[Stock, Quantity] = {}
for label, pair in (("agrn_zplus", bound_plus), ("agrn_zminus", bound_minus), ("perlecan", bound)):
    anchored = cell.stock(cytosol, "actin_anchored_dgc_" + label, U)
    parts += (
        DGCPartnerAccess(pool=pair).named("dgc_access_" + label),
        ActinAnchor(surface=pair, linker=linker, tracks=filament,
                    anchored=anchored).named("dgc_anchor_" + label),
    )
    start[anchored] = 0 * U
