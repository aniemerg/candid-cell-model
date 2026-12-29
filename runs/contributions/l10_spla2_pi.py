"""Secreted PLA2 at the cell surface makes external LPI unless PLA2R1 holds it.

Reactome R-HSA-1602377, plasma membrane with an extracellular
catalyst. The set is PLA2G1B, 2A, 2D, 2E, 2F, 5, 10 or 12A, with
PLA2R1 as regulator. PMID 12359733 compares the full human set on
vesicles and cells. Group X acts well on the zwitterionic outer
surface of intact cells, group IIA poorly, and group XIIA has the
lowest specific activity of the set. Select PLA2G10 for that
reason over the listed PLA2G12A (PMID 11031251), which would give a
negligible flux. PMID 11830583 shows a soluble PLA2 receptor that
binds and inhibits secreted PLA2, mouse plasma and receptor.

Limits. The external enzyme cohort, the exposed share of surface PI
and capture by PLA2R1. Surface PI is the l11_scp2 pool that PI4KA,
PI4K2B and TMEM24 also use. Next uses. LPI forms outside the cell,
where GPR55 reads it without an export step, unlike ER LPI in
l10_cpla2_pi. The released arachidonate joins the outside pool that
FATP4 passes back in.

Optional context. Supply 0 or 0.1 U external PLA2G10 with surface
PI and GPR55, then add 0.5 U PLA2R1. Follow external LPI, G13
exchange, PI left for PI4P and arachidonate uptake. One backbone
per PI or LPI, one C20 per release. The enzyme is free or held.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gpr55 import lpi as outside_lpi
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l08_fatp4 import aa_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_scp2 import surface as pm_pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfacePiHydrolysis(Component):
    source = (
        "R-HSA-1602377, PMID 12359733. Assume 1/(U T) at unit enzyme "
        "and fully exposed substrate, the recruited cPLA2alpha scale of "
        "l10_cpla2_pi, with no vesicle rate transferred. PI sits mainly "
        "in the inner leaflet. The cell has no leaflet-resolved PI, so "
        "assume a 0.1 exposed share of the surface pool with fast "
        "exchange between leaflets, and the 0.5 sn-2 arachidonoyl share "
        "used for ER PI. Both are replaceable. Millimolar bath calcium "
        "saturates the enzyme and is buffered. Water and protons implicit."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    exposed = parameter(0.1, within=(0, 1))
    eligibility = parameter(0.5, within=(0, 1))
    cleave = cycle(rate=activity * exposed * eligibility * enzyme * substrate,
                   per_cycle=[move(1, substrate, product), form(1, acid)], publish_extent=True)


class Pla2r1Capture(NucleosomeContact):
    source = (
        "PMID 11830583. One enzyme per receptor, inactive while held. "
        "Borrow the generic 1/(U T) capture and 2 T residence. Binding "
        "selectivity of the human receptor across the set is unresolved. "
        "Internalization of the held enzyme is not modeled."
    )


enzyme = cell.stock(cytosol, "outside_pla2g10", U)
receptor = cell.stock(cytosol, "surface_pla2r1", U)
held = cell.stock(cytosol, "surface_pla2r1_pla2g10", U)
parts: tuple[Component, ...] = (
    SurfacePiHydrolysis(enzyme=enzyme, substrate=pm_pi, product=outside_lpi,
                        acid=aa_out).named("l10_spla2_pi_hydrolysis"),
    Pla2r1Capture(reader=enzyme, free=receptor, bound=held).named("l10_pla2r1_pla2g10_capture"),
    Access(pool=enzyme).named("l10_spla2_pi_enzyme_access"),
    Access(pool=receptor).named("l10_spla2_pi_pla2r1_access"),
    synthesis(enzyme, 0 * U / T, source="Optional secreted cohort arriving in the bath, mature form."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T bath clearance of the free enzyme."),
    synthesis(receptor, 0 * U / T, source="Optional surface receptor cohort."),
    degradation(receptor, 0.05 / T, source="Assume a 20 T surface lifetime of the free receptor."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, receptor: 0 * U, held: 0 * U}
