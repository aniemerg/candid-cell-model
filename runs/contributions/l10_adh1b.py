"""P00325. Optional cytosolic beta1 homodimer using free retinol.

PMC2884996 models NADH inhibition of human ADH1B1 retinol oxidation.
MAR03905 adds a finite ethanol cohort to the same sites. MAR20067
adds all-trans-4-hydroxyretinol oxidation (P00325 PMID 15369820).
Assume retinol must dissociate from RBP1. Retinal
then enters the shared reductase pool and NADH is available to LDH.
At fixed free retinol compare retinal supply and DERA condensation.
Each oxidation returns one NADH and preserves the C2 or C20 chain.
Assume trace propanediol during this comparison and buffered H+.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_por import SterolHydroxylation, active as por, nadph, nadp, oxygen
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l06_cyp27a1 import alcohol as tetrol_m, aldehyde as aldehyde_m
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_dera import aldehyde as acetaldehyde
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolTransfer(Component):
    source = (
        "MAR01608 and PMC3735944 human hepatic ADH1B bile alcohol "
        "oxidation. Assume 0.1/T reversible exchange of free 25R "
        "tetrol with cytosol and 1/T aldehyde return under sustained "
        "CYP27A1 oxidation. Effective rates include membrane partition. "
        "Compare THCA delivery and NADPH use at fixed triol. Each "
        "cytosolic detour bypasses one mitochondrial O2 and NADPH "
        "charge, generating one cytosolic NADH instead."
    )
    inner: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    exchange = parameter(0.1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    expose = flow(source=inner, target=outer, rate=exchange * inner)
    recover = flow(source=outer, target=inner, rate=exchange * outer)
    finish = flow(source=aldehyde, target=acceptor, rate=delivery * aldehyde)


class RetinolHydroxylation(SterolHydroxylation):
    source = (
        "PMC23981 mouse ES cell CYP26-dependent retinol metabolism. "
        "Conditionally transfer the first hydroxylation to ER CYP26A1. "
        "Borrow POR pairing, 0.5 U lipid midpoint, 1 U oxygen and "
        "NADPH midpoints and 1/T turnover from l03_por. Assume "
        "productive coupling, buffered water and protons. Compare "
        "LRAT ester and ADH1B retinal formation at equal retinol supply."
    )


class RedoxRetinolOxidation(Component):
    source = (
        "Assume competing pyridine nucleotides and independent retinol "
        "occupancy at unit U scales. Choose 1/T maximum to match ADH1A "
        "0.25 U/T at unit enzyme, free retinol and NAD without NADH. "
        "Restrict to net oxidation before aldehydes accumulate. "
        "PMC3756590 Table 1 human ADH1B*1 ethanol Km 0.05 mM at "
        "1 mM/U. Assume equal maximal turnover with mutually exclusive "
        "alcohol binding as motivated by PMC2884996. Total hepatocyte "
        "copies (PMID 35579278) do not resolve active beta1 dimers. "
        "RHEA:55937 and 60633. P00325 PMID 15369820 beta1 apparent "
        "Km values 4 µM for 4-hydroxyretinol and 25 µM for "
        "4-oxoretinal reduction. Assume 10 µM/U free retinoid "
        "and parent retinol midpoint for 4-oxoretinol. MAR20068 "
        "supplies oxidation direction, assay supports reduction. "
        "Assume equal turnover in both directions. Compare net "
        "4-oxo alcohol supply from a finite 4-oxo aldehyde pulse "
        "against ethanol use. No implicit conversion of 4-OH to 4-oxo. "
        "Assume same 1 U midpoint and 1/T turnover for accessible "
        "5beta-cholestane-3alpha,7alpha,12alpha,26-tetrol."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    hydroxy_aldehyde: Stock = reads_amount(U)
    oxo: Stock = reads_amount(U)
    oxo_aldehyde: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    sterol_al: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _retinol = alcohol / (1 * U)
    _ethanol = c2 / (0.05 * U)
    _oh = hydroxy / (0.4 * U)
    _ketol = oxo / (1 * U)
    _oxo_aldehyde = oxo_aldehyde / (2.5 * U)
    _tetrol = sterol / (1 * U)
    _available = turnover * enzyme / (1 * U + oxidized + reduced) / (
        1 + _retinol + _ethanol + _oh + _ketol + _oxo_aldehyde + _tetrol
    )
    _sites = _available * oxidized
    oxidize_side_chain = cycle(
        rate=_sites * _tetrol,
        per_cycle=[move(1, sterol, sterol_al), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    oxidize_oxo = cycle(
        rate=_sites * _ketol,
        per_cycle=[move(1, oxo, oxo_aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    reduce_oxo = cycle(
        rate=_available * reduced * _oxo_aldehyde,
        per_cycle=[move(1, oxo_aldehyde, oxo), move(1, reduced, oxidized)],
        publish_extent=True,
    )
    oxidize_oh = cycle(
        rate=_sites * _oh,
        per_cycle=[move(1, hydroxy, hydroxy_aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    ethanol_flux = cycle(
        rate=_sites * _ethanol,
        per_cycle=[move(1, c2, short), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=_sites * _retinol,
        per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_adh1b1_dimer", U)
ethanol = cell.stock(cytosol, "ethanol", U)
cyp = cell.stock(cytosol, "er_active_cyp26a1", U)
hydroxy = cell.stock(cytosol, "all_trans_4_hydroxyretinol", U)
hydroxy_aldehyde = cell.stock(cytosol, "all_trans_4_hydroxyretinal", U)
oxo = cell.stock(cytosol, "all_trans_4_oxoretinol", U)
oxo_aldehyde = cell.stock(cytosol, "all_trans_4_oxoretinal", U)
tetrol = cell.stock(cytosol, "thca_25r_alcohol", U)
sterol_al = cell.stock(cytosol, "thca_25r_aldehyde", U)
route = RedoxRetinolOxidation(
    sterol=tetrol, sterol_al=sterol_al,
    oxo=oxo, oxo_aldehyde=oxo_aldehyde,
    hydroxy=hydroxy, hydroxy_aldehyde=hydroxy_aldehyde,
    c2=ethanol, short=acetaldehyde,
    enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nad, reduced=nadh,
)
parts: tuple[Component, ...] = (
    route,
    SterolTransfer(inner=tetrol_m, outer=tetrol, aldehyde=sterol_al, acceptor=aldehyde_m).named("adh1b_steroltransfer"),
    Access(pool=tetrol_m).named("matrix_thca_alcohol_access"),
    Access(pool=tetrol).named("cytosol_thca_alcohol_access"),
    RetinolHydroxylation(por=por, cyp=cyp, substrate=retinol, product=hydroxy,
                         reductant=nadph, oxidized=nadp, oxygen=oxygen),
    synthesis(cyp, 0 * U / T, source="Optional CYP26A1 cohort only."),
    degradation(cyp, 0.1 / T, source="Assume 10 T active lifetime like CYP8B1."),
    synthesis(active, 0 * U / T, source="Optional beta1 dimer pulse as for ADH1A."),
    degradation(active, 0.1 / T, source="Borrow ADH1A active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, ethanol, cyp, hydroxy, hydroxy_aldehyde, oxo, oxo_aldehyde,
                       tetrol, sterol_al)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l10_adh1b_active_access"),
)
# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=ethanol).named("bl_l10_adh1b_ethanol_access"),
)
