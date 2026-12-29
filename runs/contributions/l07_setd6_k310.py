"""An optional nuclear K310 substrate competes for the GLP reader probe.

R-HSA-8865237, PMID 21131967. Choose one accessible RelA subunit per
preassembled chromatin-associated RelA:p50 unit with unmodified K310
and S311. SETD6 adds a single methyl. Resolve recognition by the
existing isolated ankyrin probe only. The probe does not supply a
catalytic GLP subunit or imply a transcriptional response.

At matched K9me1 and SETD6 compare 0 and 0.5 U substrate. Follow
GLP probe availability for K9, G9a probe access to vacated docking
slots and SAM use alongside H2A.Z K7. One SAH and one methylated site
per transfer. Bound holds one modified unit and one GLP probe. These
prebound chromatin sites do not consume extra K9 docking capacity.
Assume a closed substrate pulse without methyl removal.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_kdm3a import glp
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setd6 import K7Transfer, enzyme, sam, sah
from runs.nuclear_inventory import cell, nucleus


class K310Transfer(K7Transfer):
    source = "PMID 21131967. Borrow H2A.Z SETD6 rate at dilute substrates. Protons buffered."


class K310Contact(NucleosomeContact):
    source = "PMID 21131967. Borrow GLP K9me1 encounter at 1 U docks and 2 T residence."


plain = cell.stock(nucleus, "chromatin_rela_p50", U)
modified = cell.stock(nucleus, "chromatin_rela_k310me1_p50", U)
bound = cell.stock(nucleus, "glp_probe_rela_k310me1_p50", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, modified, bound)}
parts: tuple[Component, ...] = (
    K310Transfer(enzyme=enzyme, acceptor=plain, marked=modified, donor=sam, coa=sah),
    K310Contact(reader=glp, free=modified, bound=bound),
    RemodelerAccess(pool=glp).named("glp_ankyrin_probe_access"),
)
