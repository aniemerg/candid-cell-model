"""Finish the BCL11B branch of esBAF and return the motor on dissociation.

Reactome R-HSA-9934024 and R-HSA-9934006, Zhang et al. PMID 25241744
(human ESCs). Resolve the BCL11B alternative only. Adapt l07_pbaf's
core exchange. Assume the GBAF cohort already contains a transferable
SMARCA4:ACTB:ACTL6A:BCL7:SS18 module. Buffer GBAF-specific partners.
Do not charge free ACTL6A or ACTB again. One available BCL11B joins
each exchanged module. Supply and degradation remain on the GBAF side.
The closed BCL11B pulse is shared with l07_bcl11b, whose epidermal
promoter context need not be enabled in this comparison.

Compare 0 and 0.5 U available BCL11B at fixed esBAF scaffold and DPF2.
The unpaired motor intermediate withholds remodeling activity until
docking. Each completed assembly restores an ATP-dependent opening
route, with no locus preference inferred. Count motor, BCL11B and
each BAF45 partner across free, intermediate and completed forms.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_bcl11b import factor
from runs.contributions.l07_esbaf45 import BAF45Binding, with_dpf2, with_phf10
from runs.contributions.l07_nbaf import NeuronalOpening
from runs.contributions.l07_pbaf import RemodelerAccess, gbaf
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class ModuleDocking(BAF45Binding):
    source = "R-HSA-9934024. Borrow upstream 1/(U T) encounter and 0.5/T release for both steps."


class StemCellOpening(NeuronalOpening):
    source = "R-HSA-9934006. Borrow nBAF 0.4/(U² T) opening and one effective ATP cost per site."


motor = cell.stock(nucleus, "esbaf_smarca4_bcl11b_module", U)
dpf = cell.stock(nucleus, "esbaf_dpf2_bcl11b", U)
phf = cell.stock(nucleus, "esbaf_phf10_bcl11b", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, dpf, phf)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=factor).named("bcl11b_access"),
    RemodelerAccess(pool=motor).named("esbaf_module_access"),
    ModuleDocking(scaffold=gbaf, partner=factor, assembled=motor).named("esbaf_motor_exchange"),
)
for label, scaffold, active in (("dpf2", with_dpf2, dpf), ("phf10", with_phf10, phf)):
    parts += (
        RemodelerAccess(pool=scaffold).named("esbaf_" + label + "_access"),
        ModuleDocking(scaffold=scaffold, partner=motor, assembled=active).named("dock_esbaf_" + label),
        StemCellOpening(enzyme=active, closed=ac.closed, opened=ac.opened,
                        atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("open_esbaf_" + label),
    )
