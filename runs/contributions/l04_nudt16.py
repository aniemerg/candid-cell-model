"""RHEA:35207, UniProt Q96DE0. An optional cytosolic IDP pulse.

Purified human His-NUDT16 (PMID 20385596, 37 C, pH 7.5, Mg present)
gave Km 0.062 micromolar for IDP. The 0.088 micromolar value concerns
dIDP, excluded here. For this illustrative compartment assume 1 U
of IDP corresponds to 1 micromolar so Km maps to 0.062 U. Model T
has no seconds calibration. Assume turnover of one substrate per
active enzyme per T, buffering Mg, water and protons. Count only
the cytosol-accessible fraction of the predominantly nuclear protein.
The recovered IMP is available to both IMPDH1 and ADSS2. Track one
phosphate per IMP, with no ATP cost or additional nucleotide source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_nak as ions, l12_impdh1 as purines
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IDPHydrolysis(Component):
    source = "Q96DE0. Michaelis-Menten regime for a single accessible diphosphate."
    enzyme: Stock = reads_amount(U)
    idp: Stock = reads_amount(U)
    imp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = 0.062 * U
    recover = cycle(
        rate=turnover * enzyme * idp / (km + idp),
        per_cycle=[spend(1, idp), form(1, imp), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nudt16", U)
idp = cell.stock(cytosol, "idp", U)
parts: tuple[Component, ...] = (
    IDPHydrolysis(enzyme=active, idp=idp, imp=purines.imp, phosphate=ions.phosphate_c),
    synthesis(active, 0.01 * U / T, source="Assume small balanced cytosolic supply."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime as for DCP2."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, idp: 0 * U}
