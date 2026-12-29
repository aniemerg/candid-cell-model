"""PMID 11353857. Desmuslin (beta-synemin) interacts with
alpha-dystrobrevin and desmin in binding studies. Test the proposed
muscle linkage on fully decorated dystrophin anchors. Vary accessible
beta sites at fixed alpha-synemin and compare syntrophin recycling
and laminin anchor release. Count one DAG1 pair, laminin-211,
dystrophin, DTNA, two SNTA1 and one exposed beta-synemin site per
tether. The input represents existing heterofilaments only.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_dmd_snta1 import SyntrophinSite, double
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DesmuslinTether(SyntrophinSite):
    source = (
        "Assume simultaneous occupancy and late filament attachment "
        "with reverse-order release. Borrow the adjacent syntrophin "
        "1/(U T) capture and 0.1/T dissociation as assembly scales. "
        "No inference of direct competition for its binding domain."
    )


site = cell.stock(cytosol, "desmin_beta_synemin_sites", U)
held = cell.stock(cytosol, "dgc_dtna_two_snta1_beta_synemin", U)
parts: tuple[Component, ...] = (DesmuslinTether(available=double, partner=site, filled=held),)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
