"""Follow an optional cytosolic ALDH3A1 cohort in the NET pulse.
Compare SAM consumption and TXNRD1 use with fixed MAOA input.
Retain the C8 skeleton before addition of a methyl carbon to
vanillylmandelate. MAOA already charges the amine nitrogen.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l07_comt import MembraneCOMT, enzyme, sam, sah
from runs.contributions.l08_aldh3b1 import FattyAldehydeOxidation
from runs.contributions.l08_net import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MandelateFormation(FattyAldehydeOxidation):
    source = (
        "Human-GEM MAR06754 selects P30838 as a candidate. UniProt "
        "ALDH3A1 supports NADP+ acceptance. Specific aldehyde activity "
        "uncertain. Use l08_aldh3b1 dilute 1/(U² T) comparison with "
        "NADP+ as sole modeled cofactor. Buffer water and protons."
    )


class MandelateMethylation(MembraneCOMT):
    source = (
        "P21964 catechol O-methylation, minor meta route only. "
        "Borrow dopamine 3.3 micromolar midpoint and SAM 3.1 micromolar "
        "scale from l07_comt at negligible other catechol occupancy. "
        "Assume 1/T maximum and rapid access to membrane COMT."
    )


active = cell.stock(cytosol, "active_aldh3a1", U)
acid = cell.stock(cytosol, "3_4_dihydroxymandelate", U)
product = cell.stock(cytosol, "vanillylmandelate", U)
# ALDH3A1 forms a 2-chain enzyme. Mature ALDH3A1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh3a1_assembly = homomer(
    "ALDH3A1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P30838 (ALDH3A1), RHEA:16185. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    MandelateFormation(enzyme=active, aldehyde=aldehyde, acid=acid, oxidized=nadp, reduced=nadph),
    MandelateMethylation(enzyme=enzyme, dopamine=acid, product=product, donor=sam, spent=sah),
    synthesis(aldh3a1_assembly.chain, 0 * U/T, source="Conditional ALDH3A1 expression only."),
    degradation(active, 0.05/T, source="Assume 20 T active lifetime relative to dilute conversion."),
)
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U, product: 0 * U}
parts = (*parts, *aldh3a1_assembly.parts)
start.update(aldh3a1_assembly.start)
