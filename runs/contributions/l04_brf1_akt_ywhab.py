"""R-HSA-450406, human cytosol. PMID 17030608 links Ser92/203
phosphorylation to 14-3-3 binding and reduced decay. Assume equal
kinetics to the MK2 product in the absence of comparative affinities.
Each complex retains one intact RNA and one YWHAB binding unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_brf1_akt as akt, l04_brf1_ywhab as adaptor
from runs.contributions.l05_cap import CapAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AKTProtection(adaptor.AdaptorProtection):
    source = "R-HSA-450406. Hold the AKT product outside DCP1A recruitment."


class YWHABAccess(CapAccess):
    source = "Assume the shared cap ceiling of 5/T also applies to YWHAB availability."


protected = cell.stock(cytosol, "ywhab_diphospho_zfp36l1_rna", U)
parts: tuple[Component, ...] = (
    YWHABAccess(cap=adaptor.ywhab),
    AKTProtection(available=adaptor.ywhab, substrate=akt.bound, protected=protected),
)
start: dict[Stock, Quantity] = {protected: 0 * U}
