"""Retinal pigment epithelium pulse, ending before intercellular handoff.

Interpret the LRAT/AWAT2 ester cohort as all-trans retinyl palmitate.
Compare palmitate available to ACSL1 at fixed ester input. Sum ester,
11-cis alcohol and aldehyde with other upstream retinoids. Keep retinal
here distinct from rod outer-segment chromophore in l03_rho.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import RetinolOxidation
from runs.contributions.l11_rbp1 import ester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CisIsomerization(Component):
    source = (
        "Q16518 RHEA:31771, PMC2777724 membrane-associated RPE65, "
        "PMID 25112876 apparent retinyl palmitate Km 0.35 micromolar. "
        "Assume accessible membrane substrate equivalent to 1 micromolar "
        "per U. Use 0.25/T saturated turnover per active iron-loaded "
        "enzyme matching LRAT scale, not mass-specific Vmax. Water "
        "and protons buffered. Track only 11-cis product."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(0.25 / T, nonnegative=True)
    half = parameter(0.35 * U, within=(0.001, 1000))
    cleave = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                   per_cycle=[move(1, substrate, alcohol), form(1, acid)], publish_extent=True)


class CisOxidation(RetinolOxidation):
    source = (
        "PMC3065351 RDH5 NAD-dependent oxidation in pigment epithelium. "
        "Assume rapid ER cofactor access from the shared redox pool and "
        "borrow HSD17B13 0.25/T hazard at unit partners for a forward pulse."
    )


rpe65, rdh5, alcohol, retinal = (
    cell.stock(cytosol, name, U) for name in
    ("er_active_rpe65", "er_active_rdh5", "rpe_11_cis_retinol", "rpe_11_cis_retinal")
)
route = CisIsomerization(enzyme=rpe65, substrate=ester, alcohol=alcohol, acid=palmitate)
oxidation = CisOxidation(enzyme=rdh5, alcohol=alcohol, aldehyde=retinal, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    route, oxidation,
    *(part for protein in (rpe65, rdh5) for part in (
        synthesis(protein, 0 * U / T, source="Optional pigment epithelium cohort only."),
        degradation(protein, 0.1 / T, source="Borrow LRAT 10 T mean lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rpe65, rdh5, alcohol, retinal)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=rpe65).named("bl_l11_rpe65_rpe65_access"),
)
