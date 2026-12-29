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

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_por import SterolHydroxylation, active as por, nadph, nadp, oxygen
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_dera import aldehyde as acetaldehyde
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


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
        "RHEA:55937 assume parent retinol affinity for its 4-OH "
        "derivative. Keep the resulting C20 aldehyde distinct."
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
    turnover = parameter(1 / T, nonnegative=True)
    _retinol = alcohol / (1 * U)
    _ethanol = c2 / (0.05 * U)
    _oh = hydroxy / (1 * U)
    _sites = turnover * enzyme * oxidized / (1 * U + oxidized + reduced) / (1 + _retinol + _ethanol + _oh)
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
route = RedoxRetinolOxidation(
    hydroxy=hydroxy, hydroxy_aldehyde=hydroxy_aldehyde,
    c2=ethanol, short=acetaldehyde,
    enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nad, reduced=nadh,
)
parts: tuple[Component, ...] = (
    route,
    RetinolHydroxylation(por=por, cyp=cyp, substrate=retinol, product=hydroxy,
                         reductant=nadph, oxidized=nadp, oxygen=oxygen),
    synthesis(cyp, 0 * U / T, source="Optional CYP26A1 cohort only."),
    degradation(cyp, 0.1 / T, source="Assume 10 T active lifetime like CYP8B1."),
    synthesis(active, 0 * U / T, source="Optional beta1 dimer pulse as for ADH1A."),
    degradation(active, 0.1 / T, source="Borrow ADH1A active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, ethanol, cyp, hydroxy, hydroxy_aldehyde)
}
