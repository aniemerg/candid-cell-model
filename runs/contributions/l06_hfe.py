"""Q30201, PMID 12704209. At fixed diferric transferrin vary
assembled HFE and compare TFRC delivery of two-iron cargo,
TFR2 occupancy and ferritin supply. Count one TFRC site in
each bound HFE complex in addition to available, transferrin-
bound and recycling sites. No hepcidin response inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tfr2 import tfrc
from runs.contributions.l05_mitf_ywha import AdapterBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceCompetition(AdapterBinding):
    source = (
        "PMID 15056661 direct competition per receptor chain. Allow "
        "the two sites of a TFRC dimer to bind different partners. "
        "One preassembled HFE:beta2-microglobulin per occupied site. "
        "Assume 1/(U T) capture and 2 T residence matching the TFRC "
        "reference at unit ligand. Closed surface HFE pulse with no "
        "internalization of HFE-bound sites in the short interval."
    )


hfe = cell.stock(cytosol, "surface_hfe_b2m", U)
bound = cell.stock(cytosol, "surface_hfe_b2m_tfrc", U)
parts: tuple[Component, ...] = (
    SurfaceCompetition(factor=hfe, vacant=tfrc, bound=bound),
    Access(pool=tfrc).named("available_tfrc_site_access"),
)
start: dict[Stock, Quantity] = {hfe: 0 * U, bound: 0 * U}
