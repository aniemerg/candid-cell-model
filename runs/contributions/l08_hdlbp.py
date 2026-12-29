"""R-HSA-8858252. A surface HDL-binding site holds HDL away from SR-BI.

PMID 11284697 (Bocharov 2001, human fetal hepatocytes and HepG2):
a 95 kDa surface protein binds HDL3 with Kd 1.67 microgram/mL.
Association plateaus in 15 to 30 min and dissociation is complete
in 30 min. ApoA-I and apoA-II are recognized, LDL is not. Trypsin
removes about 70% of HepG2 HDL binding. Reactome assigns the site
to HDLBP (vigilin, Q00341). The abstract does not name the gene, so
the assignment is Reactome's. No lipid transfer through the site
is reported and none is coded.

One site holds one HDL particle reversibly. The free partner that
becomes limiting is offered HDL of l08_ildr1. SR-BI docking, PLTP
and CETP draw the same particles, so occupied sites lower selective
ester uptake and disassembly in l08_scarb1_hdl and free cholesterol
exchange in l11_scarb1. A held particle returns intact.

Sites are an optional cohort, zero by default. Zero is a default,
not a measurement. LDL exclusion is kept by not connecting LDL.

Compare SR-BI occupancy and HDL ester uptake at equal HDL across
site supply. Count held particles in HDL totals. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HdlHolding(TransContact):
    source = (
        "PMID 11284697. Binding and its reversibility are measured. "
        "The Kd is in mass units and is not mapped to U. Borrow the "
        "1/(U T) HDL docking scale of l11_scarb1 and assume a 0.5/T "
        "release, so association and dissociation run on similar "
        "times as observed. No affinity ranking against SR-BI is "
        "transferred. One particle per site."
    )


free = cell.stock(cytosol, "surface_hdlbp_sites", U)
held = cell.stock(cytosol, "hdlbp_bound_hdl", U)
parts: tuple[Component, ...] = (
    HdlHolding(receptor=free, sites=hdl, occupied=held).named("l08_hdlbp_hdl_holding"),
    Access(pool=free).named("l08_hdlbp_site_access"),
    synthesis(free, 0 * U / T, source="Optional surface site delivery. Zero is a default."),
    degradation(free, 0.1 / T, source="Assume 10 T residence of unoccupied sites."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
