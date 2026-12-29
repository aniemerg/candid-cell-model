"""R-HSA-1602417. Secreted PLA2 opens exofacial PC at sn-2 and the
1-acyl LPC it leaves behind is carried back in by MFSD2A.

Reactome places this event at the plasma membrane with an
extracellular catalyst: PC [plasma membrane] + H2O gives 1-acyl LPC
[plasma membrane] + LCFA(-) [plasma membrane]. The listed catalyst set
is PLA2G1B, 2A, 2D, 2E, 2F, 3, 5, 10 and 12A, negatively regulated by
the shed PLA2R1 ectodomain (R-HSA-8864275).

Enzyme choice. The queue named PLA2G12A Q9BZM1. Singer et al. 2002
(J Biol Chem 277:48535-49, PMID 12359733) measured the whole human set
on vesicles: specific activity spans four orders of magnitude, and the
group V and X enzymes are the two that hydrolyze PC-rich vesicles
efficiently and release arachidonate from intact cells, while group XIIA
sits at the bottom. Pan et al. 2002 (J Biol Chem 277:29086-93, PMID
12161451) solved human group X and found an electrostatically neutral
interfacial surface, as active on zwitterionic as on anionic bilayers,
predicted to target the PC-rich outer surface of mammalian cells. So
select PLA2G10 for the PC branch, as l10_spla2_pi already did for
surface PI and l10_pla2g2a_pa did for exposed PA, and reuse that same
outside_pla2g10 cohort rather than declare a second secreted pool.
Taking the queued PLA2G12A (PMID 11031251) would give a negligible flux.

What limits the step. Three existing quantities, none of them new here.
(1) The exofacial PC cohort outer_pc, owned by l05_atp8b2: the ATP8B2
flip pulls it inward, ABCA1 (l09_abca1) pushes it outward, ANO3
(l01_ano3) scrambles both ways, and apoA-I lipidation (l04_apoa1_ppara),
apoA-II (l10_apoa2) and PLTP (l08_pltp_abca1) draw on it. l01_ano3
already holds the one proportional share policy for that stock, so this
new demand is rationed against theirs and HDL assembly sees less surface
PC whenever the secreted enzyme is active. No policy is added here.
(2) The free enzyme. l10_spla2_pi already captures outside_pla2g10 on
surface PLA2R1 and clears it from the bath; held enzyme is inactive, so
a PLA2R1 pulse slows this reaction too (PMID 11830583, a soluble PLA2
receptor that binds and inhibits secreted PLA2 in mouse plasma).
(3) Extracellular calcium, the catalytic cofactor, read from the
external_calcium_aliquot of l11_pkd1l3. l10_spla2_pi assumed millimolar
bath calcium saturates the enzyme and left it out; here it is explicit,
because every surface channel in the cell drains that same aliquot, so
sustained calcium entry withdraws the cofactor for surface hydrolysis.
Calcium is read, never spent: it is a cofactor, not a substrate.

The next use of the product. outer_lpc_palmitate is the pool MFSD2A
(l12_mfsd2a) imports with sodium; inside, it reaches the ER-accessible
1-acyl LPC of l12_pnpla6, where PNPLA6 releases glycerophosphocholine or
MBOAT2 (l06_scd5) re-acylates it to PC with oleoyl-CoA. The released
oleate joins outside_oleate, which FATP4 (l08_fatp4) traps and activates
to the very oleoyl-CoA that re-acylation needs. So one surface cleavage
feeds both halves of a Lands cycle that already exists across three
modules, and nothing had been producing outer_lpc_palmitate before this.

Counts. One glycerophosphocholine backbone per cleavage, moved from
outer PC to outer LPC, plus one free fatty acid. Water and protons are
implicit, as in the sibling sPLA2 modules.

Optional context. Supply 0 or 0.1 U external PLA2G10, then add 0.5 U
surface PLA2R1, then open PKD1L3 channels to drain the calcium aliquot.
Follow outer PC left for ATP8B2 and apoA-I, outer LPC, MFSD2A uptake,
glycerophosphocholine and outside oleate. Implemented from the equations
and parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_atp8b2 import outer as outer_pc
from runs.contributions.l08_fatp4 import outside as outside_oleate
from runs.contributions.l10_spla2_pi import enzyme as outside_pla2g10
from runs.contributions.l11_pkd1l3 import bath as outside_calcium
from runs.contributions.l12_mfsd2a import outer as outer_lpc


class SurfacePcHydrolysis(Component):
    source = (
        "R-HSA-1602417, catalyst PLA2G10 O15496 from the listed set. "
        "Measured, PMID 12359733: head-group specificity at the catalytic "
        "site is similar across the mammalian set, so the 1/(U T) "
        "per-enzyme scale l10_spla2_pi set for the same enzyme on surface "
        "PI transfers to PC; the absolute value stays assumed, since no "
        "per-enzyme cellular rate is reported. Measured, same paper: sn-2 "
        "polyunsaturated versus saturated discrimination is under 6-fold, "
        "within the resolution here, so the whole outer cohort is eligible "
        "at one rate. Unlike the surface PI of l10_spla2_pi, which is "
        "mainly inner-leaflet and took an assumed 0.1 exposed share, "
        "outer_pc is already the exofacial pool the flippase and floppase "
        "maintain, so exposure is 1. Measured, same paper: apparent "
        "dissociation constants for calcium activation lie between 1 and "
        "225 micromolar depending on the phospholipid substrate. Borrowed: "
        "about 1.2 millimolar ionized extracellular calcium in human "
        "plasma, standard physiology and not from these papers. Taking the "
        "upper end of the measured range against that resting level puts "
        "half activation near a fifth of the resting aliquot, hence 0.2 U "
        "with the l11_pkd1l3 bath at 1 U; U is not mapped to a "
        "concentration, only the ratio is carried over, and the midpoint "
        "is positive so the divisor is never zero. Assumed: the exofacial "
        "cohort is 1-palmitoyl-2-oleoyl PC, matching the palmitoyl LPC "
        "pool l12_mfsd2a chose to match the PNPLA6 1-acyl cohort and the "
        "oleate l10_pla2g2a_pa releases from exposed PA; the cell has no "
        "acyl-resolved surface PC to do better. Not modeled: outer "
        "sphingomyelin and cholesterol shielding of the interface, acyl "
        "migration on the released LPC, desorption of LPC into the medium, "
        "and zymogen activation of the secreted enzyme."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    exposed = parameter(1, within=(0, 1))
    half_calcium = parameter(0.2 * U, within=(0.001, 1000))
    cleave = cycle(
        rate=activity * exposed * enzyme * substrate * calcium / (calcium + half_calcium),
        per_cycle=[move(1, substrate, lyso), form(1, acid)],
        publish_extent=True,
    )


# Every stock here is owned elsewhere: outer PC by l05_atp8b2 with the
# l01_ano3 share, the enzyme by l10_spla2_pi with its own supply, capture
# and clearance, the calcium aliquot by l11_pkd1l3, the outer LPC by
# l12_mfsd2a and the outside oleate by l08_fatp4. This module declares no
# stock and adds no starting amount, supply or loss of its own.
parts: tuple[Component, ...] = (
    SurfacePcHydrolysis(
        enzyme=outside_pla2g10, substrate=outer_pc, calcium=outside_calcium,
        lyso=outer_lpc, acid=outside_oleate,
    ).named("l10b_spla2_surface_pc_hydrolysis"),
)
start: dict[Stock, Quantity] = {}
